"""Streaming spherical Gaussian convolution using CUDA sparse matrix products.

CPU WCS and unit-sphere tree find candidates; CUDA computes true spherical
weights and accumulates all spectral/diagnostic fields. Same 1.5 arcmin FWHM,
strict 3-sigma radius and unit sample weights as the default cygrid path.
"""
import numpy as np
from scipy.spatial import cKDTree
from astropy.wcs import WCS
from .runtime import session


def xyz(lon,lat):
    l,b=np.deg2rad(lon),np.deg2rad(lat)
    return np.column_stack((np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)))


class CudaGrid:
    def __init__(self,header,cfg):
        self.shape=(header['NAXIS2'],header['NAXIS1']);y,x=np.indices(self.shape)
        self.lon,self.lat=WCS(header).celestial.all_pix2world(x.ravel(),y.ravel(),0)
        if not np.isfinite([self.lon,self.lat]).all():raise ValueError('GPU gridding requires finite output WCS pixel centres')
        self.tree=cKDTree(xyz(self.lon,self.lat));self.cfg=cfg
        self.sigma=(3/60)/2/np.sqrt(8*np.log(2));self.radius=3*self.sigma
        self.total=None;self.weights=None;self.context=None

    def grid(self,lon,lat,values):
        lon,lat=np.asarray(lon),np.asarray(lat);values=np.asarray(values)
        if values.ndim!=2 or len(lon)!=len(lat) or len(lon)!=len(values):raise ValueError('Invalid GPU grid input shapes')
        if not np.isfinite(values).all() or not np.isfinite([lon,lat]).all():raise ValueError('GPU grid requires finite spectra and coordinates')
        pixels=len(self.lon);channels=values.shape[1]
        if self.context is None:
            self.context=session(self.cfg,pixels*(channels+1)*32+values.nbytes*8)
            try:self.t,self.device=self.context.__enter__()
            except BaseException:self.context=None;raise
            self.total=self.t.zeros((pixels,channels),dtype=self.t.float64,device=self.device)
            self.weights=self.t.zeros(pixels,dtype=self.t.float64,device=self.device)
        elif channels!=self.total.shape[1]:raise ValueError('GPU grid channel count changed')
        t=self.t;d=self.device
        # Caller streams row blocks; also bound this independently for direct users.
        for a in range(0,len(lon),256):
            ll,bb=lon[a:a+256],lat[a:a+256];data=values[a:a+256]
            neighbours=self.tree.query_ball_point(xyz(ll,bb),2*np.sin(np.deg2rad(self.radius)/2)+1e-12)
            counts=np.array([len(v) for v in neighbours]);n=int(counts.sum())
            if not n:continue
            if n>2000000:raise MemoryError('GPU grid neighbourhood too large; use a coarser output pixel size')
            output=np.concatenate(neighbours).astype(np.int64);inputs=np.repeat(np.arange(len(ll)),counts)
            l1=t.as_tensor(np.deg2rad(self.lon[output]),dtype=t.float64,device=d);b1=t.as_tensor(np.deg2rad(self.lat[output]),dtype=t.float64,device=d)
            l2=t.as_tensor(np.deg2rad(ll[inputs]),dtype=t.float64,device=d);b2=t.as_tensor(np.deg2rad(bb[inputs]),dtype=t.float64,device=d)
            h=t.sin((b1-b2)/2).square()+t.cos(b1)*t.cos(b2)*t.sin((l1-l2)/2).square()
            distance=2*t.atan2(t.sqrt(h.clamp(0,1)),t.sqrt((1-h).clamp(0,1)))*180/np.pi
            good=distance<self.radius
            weight=t.exp(-.5*(distance[good]/self.sigma)**2)
            oi=t.as_tensor(output,device=d)[good];ii=t.as_tensor(inputs,device=d)[good]
            unique,inverse=t.unique(oi,sorted=True,return_inverse=True)
            matrix=t.sparse_coo_tensor(t.stack((inverse,ii)),weight,(len(unique),len(ll)),device=d).coalesce()
            block=t.as_tensor(np.ascontiguousarray(data),dtype=t.float64,device=d)
            self.total[unique]+=t.sparse.mm(matrix,block)
            self.weights[unique]+=t.sparse.mm(matrix,t.ones((len(ll),1),dtype=t.float64,device=d))[:,0]

    def get_datacube(self):
        if self.total is None:raise ValueError('No GPU grid samples supplied')
        normalized=self.total/self.weights[:,None]
        return normalized.T.cpu().numpy().astype('float32').reshape((-1,)+self.shape)

    def get_weights(self):
        if self.weights is None:raise ValueError('No GPU grid samples supplied')
        w=self.weights.cpu().numpy().astype('float32').reshape(self.shape)
        return np.broadcast_to(w,(self.total.shape[1],)+self.shape)

    def close(self):
        if self.context is not None:
            self.total=None;self.weights=None
            context=self.context;self.context=None;context.__exit__(None,None,None)
