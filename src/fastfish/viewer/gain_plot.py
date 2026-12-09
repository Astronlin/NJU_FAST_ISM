"""Inspect the gain of the selected SCI integration without another fit."""
import numpy as np
import pyqtgraph as pg
from pyqtgraph.Qt import QtWidgets


class GainDialog(QtWidgets.QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle('FISH · Calibration gain')
        self.resize(950, 650)
        layout = QtWidgets.QVBoxLayout(self)
        self.description = QtWidgets.QLabel()
        self.description.setWordWrap(True)
        layout.addWidget(self.description)
        graph = pg.GraphicsLayoutWidget()
        layout.addWidget(graph)
        self.gain = graph.addPlot(row=0, col=0)
        self.residual = graph.addPlot(row=1, col=0)
        self.residual.setXLink(self.gain)
        self.gain.addLegend()
        self.residual.addLegend()
        self.gain.setLabel('left', 'Gain', units='counts/K')
        self.residual.setLabel('left', 'Candidate / applied − 1', units='%')
        for plot in (self.gain, self.residual):
            plot.setLabel('bottom', 'Topocentric frequency', units='MHz')
            plot.getAxis('bottom').enableAutoSIPrefix(False)
            plot.getAxis('left').enableAutoSIPrefix(False)
            plot.getAxis('left').setWidth(115)
            plot.showGrid(x=True, y=True, alpha=.15)

    def set_data(self, data, polarization, selection):
        for plot in (self.gain, self.residual):
            plot.clear()
            plot.legend.clear()
        degree = int(data['gain_degree'])
        direct = degree < 0
        cal_source = bool(data.get('gain_cal_source', direct))
        method = 'Direct CAL gain (frequency-smoothed input)' if direct else f'Applied exp(polynomial degree {degree}) gain'
        if cal_source and not direct:
            method = 'CAL-derived log-cubic gain (input conversion median preserved near H I)'
        self.description.setText(
            f"{selection.get('scan', '')} / {selection.get('beam', '')} · raw row {selection.get('raw_row', '')} · {method}. "
            + ('Input CAL gain and its native-channel interpolation.' if direct else
               ('Candidate = frequency-filtered CAL-derived gain. ' if cal_source else
                'Candidate = SCI counts rebinned to reference channels / reference temperature. ')
               + 'Colored points entered the final CPU fit; gray crosses were excluded. '
               'The curve also crosses the masked H I interval.')
            + ('' if bool(data['gain_used_available']) else ' GPU preview: final clipping membership unavailable; all candidates shown in gray.')
        )
        # AA/BB temperature means do not have a single applied gain: show both.
        polarizations = [0] if polarization == 'AA' else [1] if polarization == 'BB' else [0, 1]
        for pol in polarizations:
            name, color = ('AA', '#47a8ed') if pol == 0 else ('BB', '#ed9b40')
            x = data['gain_anchor_frequency_mhz']
            candidates = data['gain_candidates'][:, pol]
            valid = np.isfinite(candidates) & (candidates > 0)
            used = data['gain_used'][:, pol] & valid
            if not bool(data['gain_used_available']):
                used = np.zeros_like(valid)
            excluded = valid & ~used
            residual = 100*(candidates / data['gain_anchor_model'][:, pol] - 1)
            self.gain.plot(data['gain_frequency_mhz'], data['gain_model'][:, pol], pen=pg.mkPen(color, width=2), name=name+' applied gain')
            for plot, values in ((self.gain, candidates), (self.residual, residual)):
                plot.plot(x[used], values[used], pen=None, symbol='o', symbolSize=5, symbolBrush=color, symbolPen=None, name=name+' anchors' if not direct else name+' CAL input')
                plot.plot(x[excluded], values[excluded], pen=None, symbol='x', symbolSize=6, symbolPen='#999999', name=name+' excluded / unused')
        self.residual.addLine(y=0, pen=pg.mkPen('#aaaaaa', style=2))
