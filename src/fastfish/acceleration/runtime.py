"""Lazy CUDA setup, bounded allocation and same-user device serialization."""
from contextlib import contextmanager
import os
import tempfile
import fcntl


def options(cfg):
    enabled=cfg.get('gpu',False)
    if not isinstance(enabled,bool):raise ValueError('gpu must be true or false')
    device=cfg.get('gpu_device',0);fraction=cfg.get('gpu_memory_fraction',.5)
    if isinstance(device,bool) or int(device)!=device or device<0:raise ValueError('gpu_device must be a nonnegative integer')
    if isinstance(fraction,bool) or not 0<float(fraction)<=.8:raise ValueError('gpu_memory_fraction must be in (0,0.8]')
    return enabled,int(device),float(fraction)


def setup(cfg):
    enabled,index,fraction=options(cfg)
    if not enabled:raise RuntimeError('CUDA operation called with gpu disabled')
    try:import torch
    except ImportError:raise RuntimeError('GPU requested: install CUDA-enabled PyTorch, or set gpu false') from None
    if not torch.cuda.is_available() or index>=torch.cuda.device_count():raise RuntimeError('GPU requested but the configured CUDA device is unavailable; set gpu false for CPU processing')
    torch.cuda.set_device(index)
    torch.cuda.set_per_process_memory_fraction(fraction,index)
    # No reduced-precision matrix products or gradients in scientific processing.
    torch.backends.cuda.matmul.allow_tf32=False
    torch.backends.cudnn.allow_tf32=False
    return torch,torch.device('cuda',index)


@contextmanager
def session(cfg,estimate=0):
    """Serialize FISH CUDA work on this user's device; never change science on OOM.

    The allocator cap is per process, not a reservation from other applications.
    A same-user lock also covers separate FISH sessions and viewer workers.
    """
    _,index,fraction=options(cfg)
    path=os.path.join(tempfile.gettempdir(),'fastfish-cuda-%d-%d.lock'%(os.getuid(),index))
    fd=os.open(path,os.O_CREAT|os.O_RDWR|os.O_NOFOLLOW,0o600)
    with os.fdopen(fd,'a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        torch,device=setup(cfg)
        free,total=torch.cuda.mem_get_info(device)
        headroom=min(free*.7,total*fraction-torch.cuda.memory_reserved(device))
        if estimate>headroom:raise MemoryError('GPU working set exceeds available headroom; lower chunk_rows/grid_channel_block or set gpu false')
        try:
            with torch.no_grad():yield torch,device
            torch.cuda.synchronize(device)
        except torch.cuda.OutOfMemoryError as exc:
            raise MemoryError('CUDA memory exhausted; products were not silently recomputed on CPU. Lower chunk/block sizes or set gpu false') from exc
        finally:
            torch.cuda.empty_cache()


def info(cfg):
    enabled,index,fraction=options(cfg)
    if not enabled:return dict(requested=False,backend='numpy/cygrid')
    with session(cfg) as (t,d):
        return dict(requested=True,backend='torch-cuda-float64',device=index,name=t.cuda.get_device_name(d),torch=t.__version__,cuda=t.version.cuda,memory_fraction=fraction,workers_per_device=1)


def grid_width(cfg,requested,pixels,fields):
    """Reduce spectral block width before launching a CUDA gridding worker."""
    with session(cfg) as (t,d):
        free,total=t.cuda.mem_get_info(d)
        _,_,fraction=options(cfg)
        budget=min(free*.65,total*fraction-t.cuda.memory_reserved(d))-256*1024**2
        width=min(int(requested),int(budget//max(1,pixels*fields*32)))
        if width<1:raise MemoryError('Not enough CUDA headroom for one grid channel; free GPU memory or use CPU')
        return width
