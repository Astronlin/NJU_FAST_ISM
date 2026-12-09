"""Native local PyQtGraph viewer backed by a persistent local/SSH worker."""
import argparse,base64,colorsys,hashlib,io,json,os,re,shlex,subprocess,sys
from collections import OrderedDict
import numpy as np
import pyqtgraph as pg
from pyqtgraph.Qt import QtCore,QtWidgets,QtGui
from pyqtgraph.graphicsItems.LegendItem import ItemSample
from fastfish.viewer.keyboard import ClassViewBox,ClassKeys
from fastfish.viewer.usability import UsabilityMixin,STEPS
Signal=QtCore.pyqtSignal if hasattr(QtCore,'pyqtSignal') else QtCore.Signal

class SpectrumAxis(pg.AxisItem):
    show_mjd = False

    def tickStrings(self, values, scale, spacing):
        if self.show_mjd and spacing > 0:
            decimals = int(np.clip(np.ceil(-np.log10(spacing)), 0, 10))
            return [f'{value:.{decimals}f}' for value in values]
        return super().tickStrings(values, scale, spacing)

class MaskSample(ItemSample):
    """Filled legend swatch matching a spectrum exclusion band."""
    def __init__(self,color):
        super().__init__(pg.PlotDataItem());self.color=color
    def paint(self,painter,*args):
        painter.setPen(pg.mkPen((*self.color,140)));painter.setBrush(pg.mkBrush((*self.color,65)))
        painter.drawRect(QtCore.QRectF(1,5,18,10))

def period_warning(report):
    """Describe each constrained automatic search without treating it as a failure."""
    searches=[]
    for component in report.get('components',[]):
        for pol in component.get('polarizations',[]):
            searches.append(('Component {} · {}'.format(component['component'],pol['polarization']),pol.get('period_search') or {}))
    for name,pol in report.get('polarizations',{}).items():
        searches.append((name,pol))
    lines=[]
    for name,search in searches:
        if not search.get('at_search_boundary'):continue
        period=search['period_MHz'];lo,hi=search['period_search_range_MHz'];edge='lower' if abs(period-lo)<abs(period-hi) else 'upper'
        lines.append('{}: {:.6g} MHz ({} limit; search {:.6g}–{:.6g} MHz)'.format(name,period,edge,lo,hi))
    if lines:return '\n'.join(lines)+'\nThe period is constrained by a search boundary. Inspect residuals/RFI and compare the range or model; this is not an automatic fit failure.'
    return 'A component period at the search limit needs inspection.' if report.get('at_search_boundary') else ''

def scan_color(name,dark=False):
    """Stable name-based hues, including when only one scan is loaded."""
    match=re.match(r'^(.*?)(\d+)$',str(name))
    prefix=match.group(1) if match else str(name)
    number=int(match.group(2)) if match else 0
    seed=int.from_bytes(hashlib.sha256(prefix.encode()).digest()[:4],'big')/2**32
    hue=(seed+number*.6180339887498949)%1
    return tuple(int(round(255*x)) for x in colorsys.hls_to_rgb(hue,.64 if dark else .42,.72))

class WrapLayout(QtWidgets.QLayout):
    """Controls wrap to available width instead of forcing a wide window."""
    def __init__(self):
        super().__init__();self.items=[];self.setContentsMargins(0,0,0,0);self.setSpacing(6)
    def addItem(self,item):self.items.append(item)
    def count(self):return len(self.items)
    def itemAt(self,index):return self.items[index] if 0<=index<len(self.items) else None
    def takeAt(self,index):return self.items.pop(index) if 0<=index<len(self.items) else None
    def expandingDirections(self):return QtCore.Qt.Orientations(0)
    def hasHeightForWidth(self):return True
    def heightForWidth(self,width):return self.arrange(QtCore.QRect(0,0,width,0),True)
    def minimumSize(self):
        result=QtCore.QSize()
        for item in self.items:
            if not item.isEmpty():result=result.expandedTo(item.minimumSize())
        return result
    def sizeHint(self):return self.minimumSize()
    def setGeometry(self,rect):
        super().setGeometry(rect);self.arrange(rect,False)
        parent=self.parentWidget()
        if isinstance(parent,WrapRow):
            height=self.heightForWidth(rect.width())
            if parent.minimumHeight()!=height:parent.setFixedHeight(height)
    def arrange(self,rect,measure):
        x=rect.x();y=rect.y();row=0;gap=self.spacing()
        for item in self.items:
            if item.isEmpty():continue
            size=item.sizeHint();width=min(size.width(),max(1,rect.width()))
            if x>rect.x() and x+width>rect.x()+rect.width():
                x=rect.x();y+=row+gap;row=0
            if not measure:item.setGeometry(QtCore.QRect(QtCore.QPoint(x,y),QtCore.QSize(width,size.height())))
            x+=width+gap;row=max(row,size.height())
        return y+row-rect.y()

class WrapRow(QtWidgets.QWidget):
    """Give a wrapping control row its actual height on small desktops."""
    def __init__(self):
        super().__init__();self.row=WrapLayout();self.setLayout(self.row)
    def resizeEvent(self,event):
        super().resizeEvent(event)
        self.update_height()
    def event(self,event):
        result=super().event(event)
        if event.type()==QtCore.QEvent.LayoutRequest and hasattr(self,'row'):self.update_height()
        return result
    def update_height(self):
        height=self.row.heightForWidth(self.width())
        if self.height()!=height:self.setFixedHeight(height)

class ImageLoader(QtCore.QThread):
    loaded=Signal(object);failed=Signal(str)
    def __init__(self,path,parent):super().__init__(parent);self.path=path
    def run(self):
        try:
            from fastfish.viewer.sky_image import load_sky_image
            self.loaded.emit(load_sky_image(self.path))
        except Exception as exc:self.failed.emit(str(exc))

class Worker(QtCore.QThread):
    ready=Signal(object);failed=Signal(str)
    def __init__(self,command):
        super().__init__();self.command=command;self.request=None;self.proc=None
    def run(self):
        try:
            if self.proc is not None and self.proc.poll() is not None:
                self.proc.stdin.close();self.proc.stdout.close();self.proc=None
            if self.proc is None:self.proc=subprocess.Popen(self.command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'))
            request=dict(self.request);request.setdefault('compress',os.path.basename(self.command[0])=='ssh')
            self.proc.stdin.write(json.dumps(request)+'\n');self.proc.stdin.flush();line=self.proc.stdout.readline()
            if not line:raise RuntimeError('Worker disconnected; check SSH authentication and server paths')
            r=json.loads(line)
            if 'error' in r:raise RuntimeError(r['error'])
            with np.load(io.BytesIO(base64.b64decode(r['arrays'])),allow_pickle=False) as z:r['data']={k:z[k] for k in z.files}
            self.ready.emit(r)
        except Exception as e:self.failed.emit(str(e))
    def shutdown(self):
        if self.proc is not None:self.proc.terminate()
        self.wait(3000)

class Viewer(UsabilityMixin,QtWidgets.QMainWindow):
    def __init__(self,command,view='baseline',has_session=True):
        super().__init__();self.setWindowTitle('FISH · native spectral workspace');self.resize(1100,750);self.state=None;self.data=None;self.masks=[];self.last_stage=None;self.plot_layout="split";self.region_preview_data=None;self.render_cache=OrderedDict();self.render_cache_bytes=0;self.grid_orders={};self.mask_signature=None;self.pending_request=None;self.data_view=None;self.syncing_spectrum_x=False;self.closing=False
        self.scan_curves={};self.scan_names=[];self.scan_groups=None;self.scan_legend=None
        self.workflow_dialog = None
        self.visible_session_path = None
        self.worker=Worker(command);self.worker.ready.connect(self.received);self.worker.failed.connect(self.error);self.worker.finished.connect(self.dispatch_pending)
        root=QtWidgets.QWidget();self.setCentralWidget(root);outer=QtWidgets.QVBoxLayout(root);outer.setContentsMargins(6,6,6,6);outer.setSpacing(4);self.outer_layout=outer
        toolbar=QtWidgets.QWidget();toolbar_layout=QtWidgets.QVBoxLayout(toolbar);toolbar_layout.setContentsMargins(0,0,0,0);toolbar_layout.setSpacing(3);outer.addWidget(toolbar)
        controls_row=WrapRow();bar=controls_row.row;toolbar_layout.addWidget(controls_row);bar.addWidget(QtWidgets.QLabel('Stage'))
        self.stage=QtWidgets.QComboBox();self.stage.addItems(STEPS);self.stage.setMinimumWidth(170);self.stage.currentTextChanged.connect(self.stage_changed);bar.addWidget(self.stage)
        for name,fn in [('Previous',lambda:self.navigate(-1)),('Next',lambda:self.navigate(1)),('Refresh',self.refresh_preview),('Full footprint',self.full_footprint),('Baseline zoom',self.baseline_zoom)]:
            button=QtWidgets.QPushButton(name);button.clicked.connect(fn);bar.addWidget(button)
            if name=='Baseline zoom':self.baseline_zoom_button=button
        self.pol=QtWidgets.QComboBox();self.pol.addItems(['AA','BB','Mean']);self.pol.currentTextChanged.connect(lambda _:self.draw());bar.addWidget(self.pol)
        self.display_tools=WrapRow();bar=self.display_tools.row;toolbar_layout.addWidget(self.display_tools);self.display_tools.hide()
        bar.addWidget(QtWidgets.QLabel('Style'));self.spectrum_style=QtWidgets.QComboBox();self.spectrum_style.addItems(['Centered steps','Lines']);self.spectrum_style.currentTextChanged.connect(lambda _:self.draw());bar.addWidget(self.spectrum_style)
        self.display_bin_label=QtWidgets.QLabel('Display bin (ch)');bar.addWidget(self.display_bin_label);self.display_bin=QtWidgets.QSpinBox();self.display_bin.setRange(1,512);self.display_bin.setValue(32);self.display_bin.valueChanged.connect(lambda _:self.draw());bar.addWidget(self.display_bin)
        image_button=QtWidgets.QPushButton('Load 2D FITS');image_button.clicked.connect(self.load_image);bar.addWidget(image_button)
        self.image_visible=QtWidgets.QCheckBox('Show image');self.image_visible.setChecked(True);self.image_visible.toggled.connect(lambda on:self.sky_image.setVisible(on));bar.addWidget(self.image_visible)
        self.theme=QtWidgets.QComboBox();self.theme.addItems(['White / black','Black / white']);bar.addWidget(self.theme)
        self.scan_colors_button=QtWidgets.QToolButton();self.scan_colors_button.setText('Scan colors');self.scan_colors_button.setCheckable(True);self.scan_colors_button.setChecked(True);self.scan_colors_button.setToolTip('Color footprint points by scan; turn off for a single color. Open the arrow menu for the legend.');self.scan_colors_button.toggled.connect(self.update_footprint);bar.addWidget(self.scan_colors_button)
        color_menu=QtWidgets.QMenu(self.scan_colors_button);self.scan_legend_action=color_menu.addAction('Show scan legend');self.scan_legend_action.triggered.connect(self.show_scan_legend);self.scan_legend_action.setEnabled(False);self.scan_colors_button.setMenu(color_menu);self.scan_colors_button.setPopupMode(QtWidgets.QToolButton.MenuButtonPopup)
        self.region_button=QtWidgets.QPushButton('Region mean (≤128)');bar.addWidget(self.region_button);self.region_button.clicked.connect(self.region_mean)
        self.gain_dialog=None
        self.gain_button=QtWidgets.QPushButton('Gain…');bar.addWidget(self.gain_button);self.gain_button.clicked.connect(self.show_gain)
        self.component_curves=[]
        self.graph=pg.GraphicsLayoutWidget();self.graph.setMinimumSize(300,200);outer.addWidget(self.graph,1)
        self.map=self.graph.addPlot(row=0,col=0,rowspan=2,viewBox=ClassViewBox(),title='Pointing footprint · click to select');self.map.setLabel('bottom','RA',units='deg');self.map.setLabel('left','Dec',units='deg');self.map.invertX(True)
        self.sky_image=pg.ImageItem(axisOrder='row-major');self.sky_image.setZValue(-100);self.map.addItem(self.sky_image,ignoreBounds=True);self.image_loader=None
        self.footprint_curve=self.map.plot(pen=None,symbol='o',symbolSize=2,symbolBrush=(100,170,220,180),symbolPen=None)
        self.lod_timer=QtCore.QTimer(self);self.lod_timer.setSingleShot(True);self.lod_timer.setInterval(80);self.lod_timer.timeout.connect(self.update_footprint)
        self.map.vb.sigRangeChanged.connect(lambda *args:self.lod_timer.start());self.map.vb.sigResized.connect(lambda *args:self.lod_timer.start())
        self.top=self.graph.addPlot(row=0,col=1,viewBox=ClassViewBox(),axisItems={'bottom':SpectrumAxis('bottom')});self.bottom=self.graph.addPlot(row=1,col=1,viewBox=ClassViewBox(),axisItems={'bottom':SpectrumAxis('bottom')});self.top.vb.sigXRangeChanged.connect(lambda view,limits:self.sync_spectrum_x(self.bottom,limits));self.bottom.vb.sigXRangeChanged.connect(lambda view,limits:self.sync_spectrum_x(self.top,limits));self.graph.ci.layout.setColumnStretchFactor(0,35);self.graph.ci.layout.setColumnStretchFactor(1,65);self.top.addLegend();self.bottom.addLegend()
        self.top.getAxis('bottom').enableAutoSIPrefix(False);self.bottom.getAxis('bottom').enableAutoSIPrefix(False);self.top.getAxis('left').enableAutoSIPrefix(False);self.bottom.getAxis('left').enableAutoSIPrefix(False)
        self.top.setLabel('left','Temperature',units='K');self.bottom.setLabel('left','Temperature',units='K');self.top.getAxis('left').setWidth(70);self.bottom.getAxis('left').setWidth(70)
        self.curves=[self.top.plot(pen=pg.mkPen(c,width=1),name=n,autoDownsample=True,downsampleMethod='peak',clipToView=True) for c,n in [('#a4acb6','Observed'),('#f471a0','Total model')]]
        self.corrected=self.bottom.plot(pen='#79baff',name='Corrected',autoDownsample=True,downsampleMethod='peak',clipToView=True)
        self.reference_markers = []
        for plot in (self.top, self.bottom):
            marker = pg.InfiniteLine(angle=90, movable=False, pen=pg.mkPen('#c88217', width=2))
            marker.setToolTip('Midpoint of the selected science integration (MJD)')
            plot.addItem(marker, ignoreBounds=True)
            marker.hide()
            self.reference_markers.append(marker)
        self.protected=pg.LinearRegionItem([-250,250],brush=(130,140,155,35),movable=False);self.top.addItem(self.protected)
        self.mask_legend=pg.LegendItem(offset=(-10,10));self.mask_legend.setParentItem(self.top.vb);self.mask_legend_signature=None
        self.region_shape=None;self.polygon_roi=None;self.roi=pg.RectROI([0,0],[0.1,0.1],pen='#f4a340');self.map.addItem(self.roi);self.roi.hide()
        self.marker=self.map.plot(pen=None,symbol='o',symbolSize=12,symbolBrush='#ffba55');self.map.scene().sigMouseClicked.connect(self.clicked)
        self.keyboard=ClassKeys(self)
        self.setup_guidance(toolbar_layout)
        self.stage.setCurrentText({'where':'Footprint','reference':'Tsys calibration','calibration':'Apply calibration','resample':'Table','baseline':'Baseline'}.get(view,'Baseline'));self.stage_changed();self.theme.currentIndexChanged.connect(self.apply_theme);self.apply_theme();self.statusBar().showMessage('Connecting to computation worker…')
        if has_session:
            self.fetch('map')
        if not has_session or view == 'cube':
            QtCore.QTimer.singleShot(0, lambda: self.show_workflow('cube' if view == 'cube' else 'project'))

    def is_remote(self):
        return self.worker.command[0] == 'ssh'

    def show_workflow(self, page=None):
        from fastfish.viewer.workflow_ui import WorkflowDialog
        if self.workflow_dialog is None:
            self.workflow_dialog = WorkflowDialog(self, Worker(self.worker.command))
        if page is None:
            page = {'Footprint': 'pointing', 'Tsys calibration': 'reference',
                    'Apply calibration': 'calibration', 'Baseline': 'baseline',
                    'Table': 'resample'}[self.stage.currentText()]
            if not self.state:
                page = 'project'
        self.workflow_dialog.select(page)
        self.workflow_dialog.show()
        self.workflow_dialog.raise_()
        self.workflow_dialog.refresh_state()

    def open_workflow_session(self, path):
        if self.closing:
            return
        if path != self.visible_session_path or (self.state or {}).get('pointing_pending'):
            request = {'op': 'open_session', 'session_path': path}
            # Never let a response from the previous dataset refill controls as new settings.
            self.data = None
            self.data_view = None
            if self.worker.isRunning():
                self.pending_request = request
            else:
                self.dispatch_request(request)
        elif self.stage.currentText() == 'Footprint':
            self.fetch('map')
        else:
            self.fetch('point')

    def load_image(self):
        if self.image_loader is not None and self.image_loader.isRunning():return
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,'Load a 2D celestial FITS image','','FITS images (*.fits *.fit *.fts);;All files (*)')
        if not path:return
        self.image_loader=ImageLoader(path,self);self.image_loader.loaded.connect(self.image_loaded);self.image_loader.failed.connect(self.error)
        self.statusBar().showMessage('Loading and aligning reference image…');self.image_loader.start()
    def image_loaded(self,result):
        self.sky_image.setImage(result['image'],autoLevels=False,levels=result['levels'])
        self.sky_image.setRect(QtCore.QRectF(*result['rect']));self.sky_image.setOpacity(.65)
        self.image_visible.setChecked(True);self.sky_image.show()
        self.statusBar().showMessage('Reference image aligned to ICRS; display only, 1–99 percentile grayscale')
    def fit_screen(self):
        screen=self.screen() if hasattr(self,'screen') else QtWidgets.QApplication.primaryScreen()
        if screen is None:return
        available=screen.availableGeometry()
        width=max(400,min(1380,available.width()-40))
        height=max(360,min(850,available.height()-60))
        self.resize(width,height)
        self.move(available.x()+20,available.y()+20)
    def apply_theme(self):
        dark=self.theme.currentIndex()==1;ink='#ffffff' if dark else '#000000';background='#000000' if dark else '#ffffff'
        self.graph.setBackground(background)
        for plot in (self.map,self.top,self.bottom):
            for name in ('left','bottom','right','top'):
                axis=plot.getAxis(name);axis.setPen(ink);axis.setTextPen(ink);axis.label.setDefaultTextColor(pg.mkColor(ink))
            plot.titleLabel.setText(plot.titleLabel.text,color=ink)
            if plot.legend is not None:
                plot.legend.setLabelTextColor(ink)
                for _,label in plot.legend.items:label.setText(label.text,color=ink)
        self.mask_legend.setLabelTextColor(ink)
        for _,label in self.mask_legend.items:label.setText(label.text,color=ink)
        self.mask_legend.setBrush(pg.mkBrush(0,0,0,220) if dark else pg.mkBrush(255,255,255,230))
        self.footprint_curve.setSymbolBrush(ink)
        for group,curve in self.scan_curves.items():curve.setSymbolBrush(scan_color(self.scan_names[group],dark))
        if self.scan_legend is not None and self.scan_legend.isVisible():self.populate_scan_legend()
        self.curves[0].setPen(pg.mkPen(ink,width=1))
        self.corrected.setPen('#79baff' if dark else '#005bb5')
    def plot_title(self,plot,text):
        plot.setTitle(text,color='#ffffff' if self.theme.currentIndex()==1 else '#000000')
    def sync_spectrum_x(self,target,limits):
        # Sync the numerical range exactly. ViewBox.setXLink aligns scene pixels
        # and can introduce a small range mismatch when axis widths differ.
        if self.syncing_spectrum_x or self.plot_layout != "split":return
        self.syncing_spectrum_x=True
        try:target.setXRange(float(limits[0]),float(limits[1]),padding=0)
        finally:self.syncing_spectrum_x=False
    def stage_changed(self):
        self.region_preview_data=None
        reference = self.stage.currentText() == 'Tsys calibration'
        for plot in (self.top, self.bottom):
            axis = plot.getAxis('bottom')
            axis.show_mjd = reference
            axis.picture = None
            axis.update()
        if not reference:
            for marker in self.reference_markers:
                marker.hide()
        stage = self.stage.currentText()
        footprint = stage == 'Footprint'
        table = stage == 'Table'
        layout = 'footprint' if footprint else 'table' if table else 'split'
        if layout != self.plot_layout:
            self.plot_layout = layout
            for plot in (self.map, self.top, self.bottom):
                if plot in self.graph.ci.items:
                    self.graph.ci.removeItem(plot)
            self.graph.ci.addItem(self.map, row=0, col=0, rowspan=2, colspan=2 if footprint else 1)
            if layout == 'split':
                self.graph.ci.addItem(self.top, row=0, col=1)
            if not footprint:
                self.graph.ci.addItem(self.bottom, row=1 if layout == 'split' else 0,
                                      col=1, rowspan=1 if layout == 'split' else 2)
        self.top.setVisible(layout == 'split')
        self.bottom.setVisible(not footprint)
        self.roi.setVisible(table and self.region_shape == 'rectangle')
        if self.polygon_roi is not None:
            self.polygon_roi.setVisible(table and self.region_shape == 'polygon')
        self.plot_title(self.map, 'Pointing footprint')
        self.map.setToolTip('Click a pointing to inspect its spectrum. Zoom for more markers.')
        self.region_button.setVisible(table)
        self.gain_button.setVisible(stage == 'Apply calibration')
        if stage != 'Apply calibration' and self.gain_dialog is not None:
            self.gain_dialog.hide()
        self.baseline_zoom_button.setVisible(stage in ('Baseline', 'Apply calibration'))
        self.pol.setVisible(not table)
        self.pol.setEnabled(not footprint)
        spectrum = not footprint and not reference
        self.spectrum_style.setEnabled(spectrum)
        self.display_bin_label.setVisible(not table)
        self.display_bin.setVisible(not table)
        self.display_bin.setEnabled(spectrum)
        self.update_guidance()
        if not footprint and hasattr(self,'ra') and self.data_view!=self.stage.currentText():self.fetch('point')
        else:self.draw()
    def refresh_preview(self):
        if self.state is not None:
            self.fetch('map' if self.stage.currentText()=='Footprint' else 'point')

    def fetch(self,op,updates=None):
        if self.closing:return
        request=dict(op=op)
        if op=='point':request['view']=self.stage.currentText()
        if updates:request['updates']=updates
        if self.worker.isRunning():
            previous = self.pending_request or {}
            if previous.get('op')=='open_session':
                return
            if op=='point' and previous.get('op')=='point' and not updates and previous.get('updates'):
                request['updates']=previous['updates']
            self.pending_request=request
            self.statusBar().showMessage('Computing; latest requested spectrum/view is queued.');return
        self.dispatch_request(request)
    def dispatch_request(self,request):
        if self.closing:return
        request=dict(request)
        if 'updates' in request:
            if self.state is None:return
            request['revision']=self.state['revision']
        self.worker.request=request
        self.statusBar().showMessage('Computing preview… Zoom and display controls remain local.');self.worker.start()
    def dispatch_pending(self):
        # A prior run's queued finished signal may arrive after a new start.
        if self.closing or self.pending_request is None or self.worker.isRunning():return
        request=self.pending_request;self.pending_request=None
        self.dispatch_request(request)
    def received(self,r):
        if self.closing:return
        self.state=r['state'];d=r['data']
        self.visible_session_path = self.state.get('session_path')
        if self.state.get('pointing_pending'):
            self.selection_label.setText('Pointing pending · open Processing workflow')
            self.statusBar().showMessage('Use the Footprint step to calculate pointing.')
            return
        self.last_preview_error=''
        self.update_selection_info();self.update_notice()
        if 'region_mean' in d:
            self.region_preview_data=d
            if self.stage.currentText() == 'Table' and self.data_view == 'Table':
                self.draw()
                self.statusBar().showMessage('Region mean preview')
            return
        if 'velocity' in d or 'reference_time' in d:self.region_preview_data=None
        if 'ra' in d:
            self.roi.setPos([float(np.median(d['ra'])),float(np.median(d['dec']))]);
            self.ra=d['ra'];self.dec=d['dec']
            self.scan_groups=d.get('scan_group',np.zeros(len(self.ra),dtype=np.uint8));self.scan_names=self.state.get('scan_names',['Selected input'])
            if len(self.scan_groups)!=len(self.ra) or (len(self.scan_groups) and int(self.scan_groups.max())>=len(self.scan_names)):raise ValueError('Footprint scan labels do not match the point coordinates')
            for curve in self.scan_curves.values():self.map.removeItem(curve)
            self.scan_curves={};self.scan_legend_action.setEnabled(True)
            if self.scan_legend is not None and self.scan_legend.isVisible():self.populate_scan_legend()
            self.full_footprint()
            self.update_selection_info()
            if self.stage.currentText()!='Footprint' and self.pending_request is None:self.fetch('point')
            else:self.statusBar().showMessage('Footprint only · {} timestamps · no SCI arrays or calibration read'.format(len(self.ra)))
            return
        self.data=d;self.data_view=self.state.get('preview_view');self.render_cache.clear();self.render_cache_bytes=0;self.grid_orders.clear()
        if self.data_view is None:self.data_view=self.stage.currentText()
        if self.data_view==self.stage.currentText():self.draw()
        self.update_notice()
        count=len(d.get('output_velocity',d.get('velocity',d.get('reference_time',[]))));self.statusBar().showMessage('Spectrum {} · {} samples · revision {} · display changes use local arrays'.format(self.state['index'],count,self.state['revision']))
    def full_footprint(self):
        if not hasattr(self,'ra'):return
        good=np.isfinite(self.ra)&np.isfinite(self.dec)
        if not good.any():return
        self.map.vb.enableAutoRange(enable=False)
        self.map.setRange(xRange=(float(self.ra[good].min()),float(self.ra[good].max())),yRange=(float(self.dec[good].min()),float(self.dec[good].max())),padding=.04)
        self.update_footprint()
    def update_footprint(self,*args):
        if not hasattr(self,'ra'):return
        from fastfish.viewer.footprint import visible_indices
        ranges=self.map.vb.viewRange();rect=self.map.vb.sceneBoundingRect()
        self.displayed_indices=visible_indices(self.ra,self.dec,ranges[0],ranges[1],rect.width(),rect.height())
        ids=self.displayed_indices
        colored=self.scan_colors_button.isChecked() and self.scan_groups is not None
        self.footprint_curve.setVisible(not colored)
        active=set()
        if colored:
            groups=self.scan_groups[ids]
            for group in np.unique(groups):
                group=int(group);active.add(group);selected=ids[groups==group]
                if group not in self.scan_curves:
                    self.scan_curves[group]=self.map.plot(pen=None,symbol='o',symbolSize=2,symbolBrush=scan_color(self.scan_names[group],self.theme.currentIndex()==1),symbolPen=None)
                curve=self.scan_curves[group];curve.setData(self.ra[selected],self.dec[selected]);curve.show()
        else:self.footprint_curve.setData(self.ra[ids],self.dec[ids])
        for group,curve in self.scan_curves.items():
            if group not in active:curve.hide()
        self.plot_title(self.map,'Pointing footprint');self.map.setToolTip('{:,} of {:,} markers shown. Zoom for detail; all pointings remain selectable.'.format(len(ids),len(self.ra)))

    def populate_scan_legend(self):
        self.scan_legend_list.clear()
        counts=np.bincount(self.scan_groups.astype(np.int64),minlength=len(self.scan_names))
        for group,count in enumerate(counts):
            if not count:continue
            name=self.scan_names[group];pixmap=QtGui.QPixmap(16,16);pixmap.fill(pg.mkColor(scan_color(name,self.theme.currentIndex()==1)))
            self.scan_legend_list.addItem(QtWidgets.QListWidgetItem(QtGui.QIcon(pixmap),'{}  ·  {:,} spectra'.format(name,int(count))))

    def show_scan_legend(self):
        if self.scan_groups is None:return
        if self.scan_legend is None:
            self.scan_legend=QtWidgets.QDialog(self,QtCore.Qt.Tool);self.scan_legend.setWindowTitle('FISH · scan colors');layout=QtWidgets.QVBoxLayout(self.scan_legend)
            label=QtWidgets.QLabel('Colors identify scans; they do not change the selection.');label.setWordWrap(True);layout.addWidget(label)
            self.scan_legend_list=QtWidgets.QListWidget();layout.addWidget(self.scan_legend_list);self.scan_legend.resize(430,360)
        self.populate_scan_legend();self.scan_legend.show();self.scan_legend.raise_()
    def error(self,msg):
        self.last_preview_error=str(msg);self.statusBar().showMessage(str(msg));self.update_notice()
    def navigate(self,delta):
        if self.stage.currentText()=='Footprint':self.statusBar().showMessage('Choose a processing view to inspect spectra');return
        if self.state:
            request=self.pending_request if self.pending_request is not None else self.worker.request if self.worker.isRunning() else None
            index=request.get('updates',{}).get('index',self.state['index']) if request is not None else self.state['index']
            self.fetch('point',dict(index=max(0,min(len(self.ra)-1,index+delta))))
    def clicked(self,event):
        if self.stage.currentText()=='Footprint' or self.map.vb.class_zoom:return
        if event.button()==QtCore.Qt.LeftButton and self.state and self.map.sceneBoundingRect().contains(event.scenePos()):
            p=self.map.vb.mapSceneToView(event.scenePos());dist=((self.ra-p.x())*np.cos(np.deg2rad(p.y())))**2+(self.dec-p.y())**2;self.fetch('point',dict(index=int(np.argmin(dist))))
    def select_region(self,shape):
        if self.stage.currentText()!='Table':
            self.statusBar().showMessage('Open Table to select a region for a mean spectrum');return
        self.map.vb.cancel_zoom()
        (x0,x1),(y0,y1)=self.map.vb.viewRange()
        dx=(x1-x0)/4;dy=(y1-y0)/4;cx=(x0+x1)/2;cy=(y0+y1)/2
        self.region_shape=shape
        self.roi.hide()
        if self.polygon_roi is not None:
            self.map.removeItem(self.polygon_roi);self.polygon_roi=None
        if shape=='rectangle':
            self.roi.setPos([cx-dx/2,cy-dy/2]);self.roi.setSize([dx,dy]);self.roi.show()
        else:
            self.polygon_roi=pg.PolyLineROI([[cx-dx/2,cy-dy/2],[cx+dx/2,cy-dy/2],[cx+dx/2,cy+dy/2],[cx-dx/2,cy+dy/2]],closed=True,pen='#f4a340')
            self.map.addItem(self.polygon_roi)
        self.statusBar().showMessage(shape.title()+' selection: drag handles to reshape, then Preview region mean. Polygon edges can add vertices.')
    def region_mean(self):
        if self.stage.currentText()!='Table':self.statusBar().showMessage('Choose Table to preview calibrated region means');return
        if self.worker.isRunning():return
        if self.region_shape is None:self.statusBar().showMessage('Put the cursor over the map and press R or P to select a region');return
        if self.region_shape=='polygon':
            vertices=[self.polygon_roi.mapToParent(pos) for _,pos in self.polygon_roi.getLocalHandlePositions()]
            request=dict(op='region',vertices=[[p.x(),p.y()] for p in vertices])
        else:
            p=self.roi.pos();z=self.roi.size();request=dict(op='region',bounds=[p.x(),p.x()+z.x(),p.y(),p.y()+z.y()])
        self.worker.request=request;self.statusBar().showMessage('Computing region preview (at most 128 spectra)…');self.worker.start()
    def baseline_zoom(self):
        if self.data is None or self.stage.currentText() in ('Footprint','Tsys calibration') or self.data_view!=self.stage.currentText():return
        x=self.data['velocity'];y=self.choose(self.data['raw_pol'] if self.stage.currentText()=='Apply calibration' else self.data['pol'])
        windows=[c['range_kms'] for c in self.state['params'].get('baseline_components',[]) if c['range_kms'] is not None]
        low=min(w[0] for w in windows) if windows else float(np.min(x));high=max(w[1] for w in windows) if windows else float(np.max(x))
        xx,yy=self.display_values(x,y);good=(abs(xx)>self.state['params']['protect_kms'])&(xx>=low)&(xx<=high)&np.isfinite(yy)
        if not good.any():self.error('No unprotected finite values in the component ranges');return
        lo,hi=np.percentile(yy[good],[2,98]);pad=max(.1,(hi-lo)*.15);self.top.setXRange(low,high);self.top.setYRange(lo-pad,hi+pad);self.bottom.setXRange(low,high);
        if self.stage.currentText()=='Apply calibration':
            cx,cy=self.display_values(x,self.choose(self.data['pol']));ok=(abs(cx)>self.state['params']['protect_kms'])&(cx>=low)&(cx<=high)&np.isfinite(cy)
            if ok.any():
                ca,cb=np.percentile(cy[ok],[2,98]);cp=max(.1,(cb-ca)*.15);self.bottom.setYRange(ca-cp,cb+cp)
        else:self.bottom.setYRange(-3,3)
        self.statusBar().showMessage('Component detail; protected H I clipped by display only')
    def display_values(self,x,y,bin_width=None):
        n=self.display_bin.value() if bin_width is None else bin_width
        if n==1:return x,y
        ids=np.arange(0,len(x),n);counts=np.minimum(n,len(x)-ids);good=np.isfinite(y);weight=np.add.reduceat(good.astype(float),ids);sums=np.add.reduceat(np.where(good,y,0.),ids);out=np.full(len(ids),np.nan);np.divide(sums,weight,out=out,where=weight>0);return np.add.reduceat(x,ids)/counts,out
    def spectrum_values(self,x,y,bin_width=None):
        n = self.display_bin.value() if bin_width is None else bin_width
        x=np.asarray(x);y=np.asarray(y);centers,values=self.display_values(x,y,n)
        if self.spectrum_style.currentText()=='Lines' or len(x)<2:return centers,values,None
        if np.any(np.diff(x)<=0):raise ValueError('Spectrum display coordinates must be strictly increasing')
        edges=np.empty(len(x)+1);edges[1:-1]=(x[:-1]+x[1:])/2;edges[0]=x[0]-(x[1]-x[0])/2;edges[-1]=x[-1]+(x[-1]-x[-2])/2
        starts=np.arange(0,len(x),n)
        return np.r_[edges[starts],edges[-1]],values,'center'
    def set_spectrum(self,curve,x,y,bin_width=None):
        xx,yy,mode=self.spectrum_values(x,y,bin_width)
        # Older PyQtGraph versions do not preserve N+1 step edges through
        # PlotDataItem's clipping/peak-downsampling. Use the explicit display
        # bins for steps; native mode is bounded by one spectrum's channels.
        curve.setData(xx,yy,stepMode=mode,autoDownsample=mode is None,clipToView=mode is None,downsample=1,connect='finite')
    def choose(self,a):return a[:,self.pol.currentIndex()] if self.pol.currentIndex()<2 else np.mean(a,axis=1)
    def prepared_draw(self):
        """Cache display arrays for this point; fitting stays in the worker.

        UI-only changes often revisit the same polarization/style. Keep this
        small LRU bounded by both bytes and entries, and clear it on new data.
        """
        s=self.stage.currentText();key=(s,self.pol.currentIndex(),self.display_bin.value(),self.spectrum_style.currentIndex())
        if key in self.render_cache:
            self.render_cache.move_to_end(key);return self.render_cache[key][0]
        d=self.data;reference=s=='Tsys calibration'
        grid='reference_time' if reference else 'velocity';x=d[grid]
        if grid not in self.grid_orders:self.grid_orders[grid]=np.argsort(x)
        order=self.grid_orders[grid];xs=x[order]
        result=dict(reference=reference,components=[])
        if reference:
            raw=self.choose(d['reference_raw'])[order];smooth=self.choose(d['reference_smooth'])[order]
            result.update(observed=(xs,raw,None),model=(xs,smooth),corrected=(xs,smooth,None))
        else:
            observed=self.choose(d['raw_pol'] if s=='Apply calibration' else d['pol'])[order]
            result['observed']=self.spectrum_values(xs,observed)
            if s=='Apply calibration':result['model']=(np.empty(0),np.empty(0))
            else:
                total=self.choose(d['broad'])[order]+self.choose(d['local'])[order]
                result['model']=self.display_values(xs,total)
            if s=='Baseline' and 'component_models' in d:
                specs=self.state['params'].get('baseline_components',[])
                for i,model in enumerate(d['component_models']):
                    spec=specs[i];name=str(i+1)+': '+('polynomial n='+str(spec['degree']) if spec['function']=='polynomial' else 'sin/cos')
                    values=self.choose(model)[order];window=spec['range_kms']
                    if window is not None:
                        values=values.copy();values[(xs<window[0])|(xs>window[1])]=np.nan
                    result['components'].append((name,self.display_values(xs,values)))
            corrected = self.choose(d['pol'] if s=='Apply calibration' else d['residual'])[order]
            result['corrected'] = self.spectrum_values(xs, corrected)
        arrays=[]
        for name in ('observed','model','corrected'):arrays.extend(a for a in result[name] if isinstance(a,np.ndarray))
        for _,pair in result['components']:arrays.extend(pair)
        seen=set();size=0
        for a in arrays:
            if id(a) not in seen:seen.add(id(a));size+=a.nbytes
        # One oversized display still renders, but is not retained in the LRU.
        if size<=32*1024**2:
            while self.render_cache and (len(self.render_cache)>=12 or self.render_cache_bytes+size>32*1024**2):
                _,(_,old_size)=self.render_cache.popitem(last=False);self.render_cache_bytes-=old_size
            self.render_cache[key]=(result,size);self.render_cache_bytes+=size
        return result
    def set_prepared_spectrum(self,curve,values):
        xx,yy,mode=values
        curve.setData(xx,yy,stepMode=mode,autoDownsample=mode is None,clipToView=mode is None,downsample=1,connect='finite')
    def update_masks(self,reference):
        windows=[] if reference else [(lo,hi,(235,90,90)) for lo,hi in self.data['rfi_velocity']]+[(lo,hi,(180,100,240)) for lo,hi in self.state['params'].get('baseline_exclusions_kms',[])]
        signature=tuple((float(lo),float(hi),tuple(color)) for lo,hi,color in windows)
        if signature!=self.mask_signature:
            for i,(lo,hi,color) in enumerate(windows):
                if i==len(self.masks):
                    region=pg.LinearRegionItem(movable=False);self.top.addItem(region);self.masks.append(region)
                region=self.masks[i];region.setRegion(sorted([lo,hi]));region.setBrush((*color,40))
                for line in region.lines:line.setPen((*color,80))
                region.show()
            for region in self.masks[len(windows):]:region.hide()
            self.mask_signature=signature
        self.protected.setVisible(not reference)
        if not reference:
            self.protected.blockSignals(True);v=self.state['params']['protect_kms'];self.protected.setRegion([-v,v]);self.protected.blockSignals(False)
        entries=[]
        if not reference:
            count=len(self.data['rfi_velocity'])
            entries.append(('Detected RFI ({})'.format(count),(235,90,90),'Observed detections; excluded from baseline fitting. Spectrum channels are retained.'))
            if self.state['params'].get('baseline_exclusions_kms'):
                entries.append(('Extra fit exclusion',(180,100,240),'User-defined baseline exclusion; not an RFI identification.'))
            if self.state['params']['protect_kms']>0:
                entries.append(('Protected H I',(130,140,155),'Protected from baseline fitting; this does not identify RFI within H I.'))
        signature=tuple((label,color) for label,color,_ in entries)
        if signature!=self.mask_legend_signature:
            self.mask_legend.clear()
            for label,color,tooltip in entries:
                sample=MaskSample(color);sample.setToolTip(tooltip);self.mask_legend.addItem(sample,label)
                self.mask_legend.items[-1][1].setToolTip(tooltip)
            self.mask_legend_signature=signature
            ink='#ffffff' if self.theme.currentIndex()==1 else '#000000';self.mask_legend.setLabelTextColor(ink)
            for _,label in self.mask_legend.items:label.setText(label.text,color=ink)
        self.mask_legend.setVisible(bool(entries))
    def show_reference_selection(self, data, new_stage):
        mjd = self.state.get('selection_info', {}).get('mjd')
        if mjd is None or not np.isfinite(mjd):
            return ''
        for marker in self.reference_markers:
            marker.setValue(mjd)
            marker.show()
        left, right = self.top.vb.viewRange()[0]
        if new_stage or not left <= mjd <= right:
            times = data['reference_time']
            if len(times):
                half_pad = 0.01 / 86400  # Keep a single timestamp from giving a zero-width range.
                self.top.setXRange(min(mjd, float(np.min(times))) - half_pad,
                                   max(mjd, float(np.max(times))) + half_pad, padding=.03)
        return f' · SCI MJD {mjd:.8f}'

    def draw_table(self, new_stage):
        data = self.region_preview_data
        if data is None:
            velocity, spectrum = self.data['output_velocity'], self.data['output']
            params = self.state['params']
            method = (f"Gaussian FWHM {params['n_g']:g} native ch" if params['spectral_mode'] == 'gaussian'
                      else f"Rebin ×{params['n_b']}")
            spacing = abs(float(velocity[-1] - velocity[0])) / (len(velocity) - 1)
            title = f'(AA + BB) / 2 · {method} · {len(velocity):,} channels · Δv {spacing:.4g} km/s'
        else:
            velocity, spectrum = data['region_velocity'], data['region_mean']
            title = f"Region mean · {self.state['region_used']} of {self.state['region_total']} spectra"
        order = np.argsort(velocity)
        self.set_spectrum(self.corrected, velocity[order], spectrum[order], bin_width=1)
        self.bottom.setLabel('left', 'Temperature', units='K')
        self.bottom.setLabel('bottom', 'LSRK velocity', units='km/s')
        self.plot_title(self.bottom, title)
        for sample, label in self.bottom.legend.items:
            if sample.item is self.corrected:
                label.setText('Resampled (K)')
        if new_stage:
            self.bottom.enableAutoRange(axis='y')
            self.bottom.setXRange(float(velocity[order[0]]), float(velocity[order[-1]]), padding=.02)

    def draw(self):
        if self.data is None or self.stage.currentText()=='Footprint' or self.data_view!=self.stage.currentText():return
        d=self.data;s=self.stage.currentText()
        if s=='Apply calibration' and 'raw_pol' not in d:self.error('Reopen the viewer to load raw SCI counts from the updated worker');return
        new_stage=s!=self.last_stage
        if new_stage:
            self.last_stage = s
        if s == 'Table':
            self.draw_table(new_stage)
            self.marker.setData([self.ra[self.state['index']]], [self.dec[self.state['index']]])
            return
        if new_stage:
            self.top.enableAutoRange()
            self.bottom.enableAutoRange(axis='y')
        prepared=self.prepared_draw();reference=prepared['reference'];self.update_masks(reference)
        label='MJD' if reference else 'LSRK velocity';units=None if reference else 'km/s'
        top_title = ('Tsys reference · raw / smoothed' if reference else 'Raw SCI counts · '+self.pol.currentText()
                     if s=='Apply calibration' else s+' · '+self.pol.currentText())
        if reference:
            top_title += self.show_reference_selection(d, new_stage)
        self.plot_title(self.top, top_title)
        self.top.setLabel('left','Raw SCI counts' if s=='Apply calibration' else 'Temperature',units=None if s=='Apply calibration' else 'K')
        self.bottom.setLabel('left','Temperature',units='K')
        for sample,label_item in self.top.legend.items:
            if sample.item is self.curves[0]:label_item.setText('Raw SCI counts' if s=='Apply calibration' else 'Raw Tsys' if reference else 'Observed')
        for sample,label_item in self.bottom.legend.items:
            if sample.item is self.corrected:label_item.setText('Calibrated (K)' if s=='Apply calibration' else 'Smoothed Tsys' if reference else 'Corrected (K)')
        self.set_prepared_spectrum(self.curves[0],prepared['observed'])
        self.curves[1].setData(*prepared['model'],stepMode=None);self.curves[1].setVisible(s!='Apply calibration')
        for sample,label_item in self.top.legend.items:
            if sample.item is self.curves[1]:
                sample.setVisible(s!='Apply calibration');label_item.setVisible(s!='Apply calibration');label_item.setText('Smoothed Tsys' if reference else 'Total baseline')
        self.top.setToolTip('Band medians are diagnostic summaries; Tsys smoothing is per frequency channel.' if reference else period_warning(self.state.get('fit_report',{})) if s=='Baseline' else '')
        # Retain graphics and legend entries when switching point or style.
        for i,(name,pair) in enumerate(prepared['components']):
            if i==len(self.component_curves):
                curve=self.top.plot(pen=pg.mkPen(pg.intColor(i,hues=max(6,len(prepared['components']))),width=1),name=name,autoDownsample=True,downsampleMethod='peak',clipToView=True)
                self.component_curves.append(curve)
            curve=self.component_curves[i];curve.setData(*pair);curve.show()
            curve.setPen(pg.mkPen(pg.intColor(i,hues=max(6,len(prepared['components']))),width=1))
            for sample,label_item in self.top.legend.items:
                if sample.item is curve:label_item.setText(name);sample.show();label_item.show()
        for curve in self.component_curves[len(prepared['components']):]:
            curve.hide()
            for sample,label_item in self.top.legend.items:
                if sample.item is curve:sample.hide();label_item.hide()
        self.set_prepared_spectrum(self.corrected,prepared['corrected'])
        self.top.setLabel('bottom',label,units=units);self.bottom.setLabel('bottom',label,units=units)
        title = ('Calibrated temperature · '+self.pol.currentText() if s=='Apply calibration'
                 else 'Smoothed Tsys' if reference else 'Baseline-subtracted spectrum')
        self.plot_title(self.bottom, title)
        if s == 'Apply calibration':
            self.update_gain()
        self.marker.setData([self.ra[self.state['index']]],[self.dec[self.state['index']]])
        if s=='Baseline' and self.state.get('fit_report',{}).get('at_search_boundary'):self.plot_title(self.top,self.top.titleLabel.text+' · period at limit')
    def show_gain(self):
        if self.stage.currentText() != 'Apply calibration' or self.data is None:
            return
        if 'gain_model' not in self.data:
            self.error('Reload the preview with the updated worker to inspect gains')
            return
        if self.gain_dialog is None:
            from fastfish.viewer.gain_plot import GainDialog
            self.gain_dialog = GainDialog(self)
        self.update_gain()
        self.gain_dialog.show()
        self.gain_dialog.raise_()

    def update_gain(self):
        if self.gain_dialog is not None and self.data is not None and 'gain_model' in self.data:
            self.gain_dialog.set_data(self.data, self.pol.currentText(), self.state.get('selection_info', {}))

    def closeEvent(self,event):
        if self.workflow_dialog is not None and self.workflow_dialog.worker.isRunning():
            self.statusBar().showMessage('Wait for the current workflow request before closing.')
            event.ignore()
            return
        if self.image_loader is not None and self.image_loader.isRunning():
            self.statusBar().showMessage('Wait for the FITS image to finish loading before closing');event.ignore();return
        if self.workflow_dialog is not None:
            self.workflow_dialog.shutdown()
        self.closing=True;self.pending_request=None
        if self.scan_legend is not None:self.scan_legend.hide()
        QtWidgets.QApplication.instance().removeEventFilter(self.keyboard)
        self.worker.shutdown();event.accept()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--remote')
    parser.add_argument('--view', choices=['where','baseline','reference','calibration','resample','cube'], default='where')
    parser.add_argument('--session-state')
    parser.add_argument('--remote-source', help='Explicit package source directory on the data host')
    parser.add_argument('--remote-python', help='Absolute path to Python with FISH installed on the data host')
    args = parser.parse_args()
    command = ['-m', 'fastfish.viewer_worker']
    if args.session_state is not None:
        command += ['--session-state', args.session_state]
    if args.remote and args.remote.startswith('-'):
        parser.error('Invalid SSH host')
    if args.remote:
        python = args.remote_python or '/usr/bin/python3'
        if not python.startswith('/'):
            parser.error('--remote-python must be an absolute path')
        source = args.remote_source
        if source is None and args.remote_python is None:
            source = '/bb8/lingrui/my_projects/FAST_pipeline_v0.0/src'
        environment = ['OPENBLAS_NUM_THREADS=1']
        if source is not None:
            environment.append('PYTHONPATH=' + shlex.quote(source))
        remote = ' '.join(environment + [shlex.join([python] + command)])
        command = ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=15', args.remote, remote]
    else:
        command.insert(0, sys.executable)
    pg.setConfigOptions(background='#ffffff', foreground='#000000', antialias=False)
    app = pg.mkQApp('FISH')
    window = Viewer(command, args.view, has_session=args.session_state is not None)
    window.fit_screen()
    window.show()
    QtCore.QTimer.singleShot(150, window.fit_screen)
    return app.exec_()


if __name__ == '__main__':
    raise SystemExit(main())
