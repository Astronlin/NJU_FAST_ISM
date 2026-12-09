"""Qt workflow controls and the equivalent commands for the data host."""
import json
import shlex

import numpy as np
import pyqtgraph as pg
from pyqtgraph.Qt import QtCore, QtWidgets

from fastfish.baseline.components import normalize_components
from fastfish.processing.workflow import STAGE_COMMANDS, STAGE_PARAMS, setting_command, stage_command


PAGES = (
    ('project', 'Open data'), ('extract', 'Extract PSRFITS CAL'), ('pointing', 'Footprint'),
    ('reference', 'Tsys calibration'), ('calibration', 'Apply calibration'),
    ('baseline', 'Baseline'), ('resample', 'Table'), ('cube', 'Cube (xy_map)'),
)

LABELS = {
    'tcal_path': 'Tcal FITS file', 'tsys_root': 'Existing Tsys folder',
    'full_cabin': 'Beam pointing model',
    'coordinate_frame': 'Map coordinates', 'workers': 'Processing workers',
    'io_workers': 'I/O workers', 'pointing_workers': 'Pointing workers', 'gpu': 'Use CUDA',
    'cal_gain_model': 'Final CAL gain curve', 'gain_method': 'Gain method', 'gain_sigma_mhz': 'CAL/Tcal Gaussian sigma (MHz; 0 = off)',
    'n_t_cal': 'ON−OFF smoothing (timestamps)', 'n_t_apply': 'Reference / direct-gain smoothing (timestamps)',
    'remove_crafts_cal': 'Subtract mean CAL (CRAFTS timing)',
    'baseline': 'Subtract baseline', 'baseline_components': 'Ordered baseline components',
    'protect_kms': 'Protect H I ± km/s', 'local_fit_kms': 'Legacy local half-width (km/s)',
    'baseline_exclusions_kms': 'Extra exclusions (km/s)', 'spectral_mode': 'Resampling method',
    'n_b': 'Native channels per bin', 'n_g': 'Target Gaussian FWHM (native channels)',
    'native_fwhm_chan': 'Native FWHM (channels)', 'velocity_range_kms': 'Output velocity (km/s)',
    'source_kind': 'Session source', 'project': 'Observation folder', 'inputs': 'SCI files or patterns', 'root': 'New run folder',
    'saved': 'Existing session JSON', 'raw': 'Raw PSRFITS paths', 'scan': 'Scan override',
    'beams': 'Feeds (comma-separated)', 'dry_run': 'Preview extraction plan',
    'catalog': 'Catalogue JSON or packaged', 'catalog_profile': 'Observation profile',
    'override_cell': 'Override prepared cell size', 'cell': 'Cell (arcmin)', 'validate': 'Validate cube',
}
POINTING_MODELS = {'Auto (prefer full cabin)': None, 'Require full cabin': True, 'Spherical offsets': False}


class VelocityEditor(QtWidgets.QWidget):
    changed = QtCore.pyqtSignal()

    def __init__(self, multiple=False):
        super().__init__()
        self.multiple = multiple
        self.rows = []
        self.layout_ = QtWidgets.QVBoxLayout(self)
        self.layout_.setContentsMargins(0, 0, 0, 0)
        if multiple:
            add = QtWidgets.QPushButton('Add interval')
            add.clicked.connect(lambda: self.add_row((800, 850)))
            self.layout_.addWidget(add)
        else:
            self.add_row((-250, 250))

    def add_row(self, pair):
        row = QtWidgets.QWidget()
        layout = QtWidgets.QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        values = []
        for value in pair:
            spin = QtWidgets.QDoubleSpinBox()
            spin.setRange(-100000, 100000)
            spin.setDecimals(4)
            spin.setValue(value)
            spin.valueChanged.connect(self.changed)
            layout.addWidget(spin)
            values.append(spin)
        if self.multiple:
            remove = QtWidgets.QPushButton('Remove')
            remove.clicked.connect(lambda: self.remove_row(row))
            layout.addWidget(remove)
        self.rows.append((row, values))
        self.layout_.insertWidget(len(self.rows) - 1, row)
        self.changed.emit()

    def remove_row(self, row):
        self.rows = [(widget, values) for widget, values in self.rows if widget is not row]
        self.layout_.removeWidget(row)
        row.deleteLater()
        self.changed.emit()

    def value(self):
        pairs = [[spin.value() for spin in values] for _, values in self.rows]
        return pairs if self.multiple else pairs[0]

    def set_value(self, values):
        if self.multiple:
            for row, _ in self.rows[:]:
                self.remove_row(row)
            for pair in values:
                self.add_row(pair)
        else:
            for spin, value in zip(self.rows[0][1], values):
                spin.setValue(value)


class BaselineEditor(QtWidgets.QWidget):
    changed = QtCore.pyqtSignal()
    invalid = QtCore.pyqtSignal(str)

    def __init__(self):
        super().__init__()
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.setSizePolicy(QtWidgets.QSizePolicy.Expanding, QtWidgets.QSizePolicy.Fixed)
        self.component_table = QtWidgets.QTableWidget(0, 7)
        table = self.component_table
        table.setHorizontalHeaderLabels(['Function', 'Degree', 'Range (km/s)', 'Period (MHz)', '↑', '↓', '×'])
        table.horizontalHeader().setSectionResizeMode(2, QtWidgets.QHeaderView.Stretch)
        for index, width in [(0, 119), (1, 58), (3, 98), (4, 28), (5, 28), (6, 28)]:
            table.setColumnWidth(index, width)
        table.setToolTip('Fit in list order. H I and detected RFI are excluded from the fit.')
        layout.addWidget(table)
        self.add_button = QtWidgets.QPushButton('+ Add component')
        self.add_button.clicked.connect(lambda: self.add_component())
        layout.addWidget(self.add_button)
        self.update_size()

    def update_size(self):
        rows = self.component_table.rowCount()
        self.component_table.setFixedHeight(max(82, min(204, 30 + 30 * rows)))
        self.add_button.setEnabled(rows < 16)

    def add_component(self, spec=None):
        spec = spec or dict(function='polynomial', degree=1, range_kms=[-1500., 1500.])
        table = self.component_table
        row = table.rowCount()
        table.insertRow(row)

        function = QtWidgets.QComboBox()
        function.addItems(['sin/cos', 'polynomial'])
        function.setCurrentText('sin/cos' if spec['function'] == 'sincos' else 'polynomial')
        degree = QtWidgets.QSpinBox()
        degree.setRange(0, 20)
        degree.setValue(spec.get('degree', 1))

        limits = spec.get('range_kms')
        window = QtWidgets.QLineEdit('full' if limits is None else ':'.join(map(str, limits)))
        window.setToolTip('Use full or min:max in LSRK km/s. The component fits and subtracts within that range.')
        if spec.get('period_MHz') is not None:
            period_text = str(spec['period_MHz'])
        elif spec.get('period_range_MHz'):
            period_text = ':'.join(map(str, spec['period_range_MHz']))
        else:
            period_text = 'auto'
        period = QtWidgets.QLineEdit(period_text)
        period.setToolTip('Use auto, a fixed MHz period, or min:max to search a period interval in MHz.')

        def update_function():
            polynomial = function.currentText() == 'polynomial'
            degree.setEnabled(polynomial)
            period.setEnabled(not polynomial)

        function.currentTextChanged.connect(update_function)
        update_function()
        for col, (widget, signal) in enumerate(((function, function.currentTextChanged),
                                                (degree, degree.valueChanged),
                                                (window, window.textChanged),
                                                (period, period.textChanged))):
            table.setCellWidget(row, col, widget)
            signal.connect(self.changed.emit)
        for col, label, delta in [(4, '↑', -1), (5, '↓', 1), (6, '×', 0)]:
            button = QtWidgets.QPushButton(label)
            table.setCellWidget(row, col, button)
            button.clicked.connect(lambda checked=False, b=button, d=delta: self.edit_component(b, d))
        self.update_size()
        self.changed.emit()

    def value(self):
        result = []
        table = self.component_table
        for row in range(table.rowCount()):
            kind = 'sincos' if table.cellWidget(row, 0).currentText() == 'sin/cos' else 'polynomial'
            window = table.cellWidget(row, 2).text().strip().lower()
            try:
                spec = dict(function=kind, range_kms=None if window == 'full' else list(map(float, window.split(':'))))
            except ValueError:
                raise ValueError(f'Component {row + 1}: range must be full or min:max in km/s.') from None
            if kind == 'polynomial':
                spec['degree'] = table.cellWidget(row, 1).value()
            else:
                period = table.cellWidget(row, 3).text().strip().lower()
                try:
                    if ':' in period:
                        spec['period_range_MHz'] = list(map(float, period.split(':')))
                    else:
                        spec['period_MHz'] = None if period == 'auto' else float(period)
                except ValueError:
                    raise ValueError(f'Component {row + 1}: period must be auto, a positive MHz value, or min:max MHz.') from None
            result.append(spec)
        return normalize_components(result)

    def set_value(self, specs):
        previously_blocked = self.blockSignals(True)
        try:
            self.component_table.setRowCount(0)
            for spec in specs:
                self.add_component(spec)
            self.update_size()
        finally:
            self.blockSignals(previously_blocked)
        self.changed.emit()

    def edit_component(self, button, delta):
        row = self.component_table.indexAt(button.pos()).row()
        if row < 0:
            return
        if delta == 0:
            self.component_table.removeRow(row)
            self.update_size()
            self.changed.emit()
        elif 0 <= row + delta < self.component_table.rowCount():
            try:
                specs = self.value()
            except ValueError as exc:
                self.invalid.emit(str(exc))
                return
            specs[row], specs[row + delta] = specs[row + delta], specs[row]
            self.set_value(specs)


class WorkflowDialog(QtWidgets.QDialog):
    def __init__(self, viewer, worker):
        super().__init__(viewer)
        self.viewer = viewer
        self.worker = worker
        self.worker.ready.connect(self.receive)
        self.worker.failed.connect(self.show_error)
        self.worker.finished.connect(self.update_controls)
        self.snapshot = {}
        self.forms = {}
        self.fields = {}
        self.field_rows = {}
        self.request_kind = None
        self.error_message = None
        self.setWindowTitle('FISH · Processing workflow')
        self.resize(1020, 740)

        layout = QtWidgets.QVBoxLayout(self)
        self.session_heading = QtWidgets.QLabel('Open or prepare a session on the data host.')
        self.session_heading.setWordWrap(True)
        self.session_heading.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        layout.addWidget(self.session_heading)
        columns = QtWidgets.QSplitter()
        layout.addWidget(columns, 1)
        self.pages = QtWidgets.QListWidget()
        self.pages.setMaximumWidth(165)
        columns.addWidget(self.pages)
        self.stack = QtWidgets.QStackedWidget()
        columns.addWidget(self.stack)
        commands_panel = QtWidgets.QWidget()
        right = QtWidgets.QVBoxLayout(commands_panel)
        self.command_heading = QtWidgets.QLabel('Equivalent commands')
        right.addWidget(self.command_heading)
        self.commands = QtWidgets.QPlainTextEdit(readOnly=True)
        self.commands.setLineWrapMode(QtWidgets.QPlainTextEdit.WidgetWidth)
        right.addWidget(self.commands, 1)
        copy = QtWidgets.QPushButton('Copy commands')
        copy.clicked.connect(lambda: QtWidgets.QApplication.clipboard().setText(self.commands.toPlainText()))
        right.addWidget(copy)
        columns.addWidget(commands_panel)
        columns.setStretchFactor(1, 3)
        columns.setStretchFactor(2, 2)
        columns.setSizes([150, 480, 330])

        for key, title in PAGES:
            self.pages.addItem(title)
            widget = QtWidgets.QWidget()
            form = QtWidgets.QFormLayout(widget)
            form.setFieldGrowthPolicy(QtWidgets.QFormLayout.AllNonFixedFieldsGrow)
            scroll = QtWidgets.QScrollArea()
            scroll.setWidgetResizable(True)
            scroll.setWidget(widget)
            self.stack.addWidget(scroll)
            self.forms[key] = form
            self.fields[key] = {}
            self.field_rows[key] = {}
        self.edit_actions = []
        self.build_forms()

        self.message = QtWidgets.QLabel()
        self.message.setWordWrap(True)
        self.message.setTextInteractionFlags(QtCore.Qt.TextSelectableByMouse)
        layout.addWidget(self.message)
        self.log = QtWidgets.QPlainTextEdit(readOnly=True)
        self.log.setMaximumHeight(100)
        self.log.hide()
        layout.addWidget(self.log)
        actions = QtWidgets.QHBoxLayout()
        self.refresh = QtWidgets.QPushButton('Refresh')
        self.refresh.clicked.connect(self.refresh_state)
        actions.addWidget(self.refresh)
        actions.addStretch(1)
        self.apply = QtWidgets.QPushButton('Apply settings')
        self.apply.clicked.connect(lambda: self.perform(apply_only=True))
        actions.addWidget(self.apply)
        self.run = QtWidgets.QPushButton()
        self.run.clicked.connect(lambda: self.perform())
        actions.addWidget(self.run)
        close = QtWidgets.QPushButton('Close')
        close.clicked.connect(self.close)
        actions.addWidget(close)
        layout.addLayout(actions)

        self.pages.currentRowChanged.connect(self.page_changed)
        self.poll = QtCore.QTimer(self, interval=3000)
        self.poll.timeout.connect(self.poll_job)
        self.poll.start()
        self.pages.setCurrentRow(0)

    @property
    def page(self):
        return PAGES[max(0, self.pages.currentRow())][0]

    def field(self, page, key, kind='text', choices=(), value=None, browse=None):
        if kind == 'bool':
            widget = QtWidgets.QCheckBox()
            widget.setChecked(bool(value))
            signal = widget.toggled
        elif kind == 'choice':
            widget = QtWidgets.QComboBox()
            widget.addItems(choices)
            signal = widget.currentTextChanged
        elif kind == 'int':
            widget = QtWidgets.QSpinBox()
            widget.setRange(*choices)
            widget.setValue(value or choices[0])
            signal = widget.valueChanged
        elif kind == 'number':
            widget = QtWidgets.QDoubleSpinBox()
            widget.setDecimals(6)
            widget.setRange(*choices)
            widget.setValue(value if value is not None else choices[0])
            signal = widget.valueChanged
        elif kind == 'components':
            widget = BaselineEditor()
            widget.invalid.connect(self.show_error)
            signal = widget.changed
        elif kind in ('range', 'windows'):
            widget = VelocityEditor(multiple=kind == 'windows')
            signal = widget.changed
        elif kind == 'lines':
            widget = QtWidgets.QPlainTextEdit()
            widget.setMaximumHeight(76)
            widget.setPlaceholderText('One path or pattern per line')
            signal = widget.textChanged
        else:
            widget = QtWidgets.QLineEdit()
            if value is not None:
                widget.setText(value)
            signal = widget.textChanged
        self.fields[page][key] = (widget, kind)
        signal.connect(self.update_commands)
        row = widget
        if browse and not self.viewer.is_remote():
            row = QtWidgets.QWidget()
            bar = QtWidgets.QHBoxLayout(row)
            bar.setContentsMargins(0, 0, 0, 0)
            bar.addWidget(widget, 1)
            button = QtWidgets.QPushButton('Browse…')
            button.clicked.connect(lambda: self.browse(widget, browse))
            bar.addWidget(button)
        if kind == 'components':
            self.forms[page].addRow(QtWidgets.QLabel(LABELS[key]))
            self.forms[page].addRow(row)
        else:
            self.forms[page].addRow(LABELS[key], row)
        self.field_rows[page][key] = row
        return widget

    def browse(self, widget, mode):
        if mode == 'folder':
            value = QtWidgets.QFileDialog.getExistingDirectory(self, 'Choose folder')
        elif mode == 'files':
            files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, 'Choose FITS files', filter='FITS (*.fits)')
            value = '\n'.join(files)
        else:
            value, _ = QtWidgets.QFileDialog.getOpenFileName(self, 'Choose file')
        if value:
            if isinstance(widget, QtWidgets.QPlainTextEdit):
                widget.setPlainText(value)
            else:
                widget.setText(value)

    def note(self, page, text):
        label = QtWidgets.QLabel(text)
        label.setWordWrap(True)
        self.forms[page].addRow(label)
        return label

    def button(self, page, text, action):
        button = QtWidgets.QPushButton(text)
        button.clicked.connect(action)
        self.forms[page].addRow(button)
        return button

    def build_forms(self):
        self.note('project', 'Paths refer to the system that reads the data.')
        self.field('project', 'source_kind', 'choice', ('New observation', 'Bundled example', 'Saved session'))
        self.field('project', 'project', browse='folder')
        self.field('project', 'inputs', 'lines', browse='files')
        self.field('project', 'root', value='~/fish-run')
        self.field('project', 'saved', browse='file')
        self.note('extract', 'Uses the CRAFTS high-cadence ON/OFF convention for pulsar-backend PSRFITS. Confirm the timing and phase in the observation record. Start with an extraction plan.')
        self.field('extract', 'project', browse='folder')
        self.field('extract', 'raw', 'lines', browse='files')
        self.field('extract', 'scan')
        self.field('extract', 'beams')
        self.field('extract', 'dry_run', 'bool', value=True)
        self.note('pointing', 'Project options apply before pointing is calculated.')
        self.field('pointing', 'tcal_path', browse='file')
        self.field('pointing', 'tsys_root', browse='folder')
        self.field('pointing', 'full_cabin', 'choice', tuple(POINTING_MODELS))
        self.field('pointing', 'coordinate_frame', 'choice', ('icrs', 'galactic'))
        for key in ('workers', 'io_workers', 'pointing_workers'):
            self.field('pointing', key, 'int', (1, 64))
        self.reference_notes = {}
        for page in ('reference', 'calibration'):
            self.reference_notes[page] = self.note(page, '')
            self.field(page, 'gain_method', 'choice', ('sci_tsys_gain_transfer', 'cal_onoff_direct'))
            self.field(page, 'gain_sigma_mhz', 'number', (0, 100), value=0)
            self.field(page, 'cal_gain_model', 'choice', ('interpolate', 'log_cubic'))
            self.fields[page]['cal_gain_model'][0].setToolTip(
                'Direct CAL gain only. Log-cubic excludes H I/RFI anchors and preserves the input conversion median within +/-0.125 MHz of H I. Science channels are not smoothed.')
            for key in ('n_t_cal', 'n_t_apply'):
                self.field(page, key, 'int', (1, 100000))
        self.field('reference', 'remove_crafts_cal', 'bool')
        self.field('calibration', 'catalog', browse='file', value='packaged')
        self.field('calibration', 'catalog_profile')
        self.edit_actions.append(('calibration', self.button('calibration', 'Load catalogue', self.load_catalog)))
        self.button('calibration', 'Copy load catalogue command', self.copy_catalog_command)
        self.field('baseline', 'baseline', 'bool')
        self.field('baseline', 'protect_kms', 'number', (0, 100000))
        self.field('baseline', 'baseline_exclusions_kms', 'windows')
        self.field('baseline', 'baseline_components', 'components')
        self.note('baseline', 'Apply settings to refresh the spectrum viewer. Run baseline fits the loaded selection.')
        self.field('resample', 'spectral_mode', 'choice', ('rebin', 'gaussian'))
        self.field('resample', 'n_b', 'int', (1, 100000))
        for key in ('n_g', 'native_fwhm_chan'):
            self.field('resample', key, 'number', (0.000001, 100000))
        self.fields['resample']['n_g'][0].setToolTip(
            'Gaussian mode only. Sets both the target spectral FWHM and the channel spacing, in native channel widths.')
        self.field('resample', 'velocity_range_kms', 'range')
        self.note('resample', 'After Apply settings, see the resampled (AA + BB) / 2 in the spectrum viewer’s Table view.')
        for page in STAGE_COMMANDS:
            self.field(page, 'gpu', 'bool')
        self.note('cube', 'Use a completed spectral table and its saved pointings. An explicit cell size makes a new spatial grid.')
        self.teaching_cube_note = QtWidgets.QLabel(
            'Teaching cube · 32 M01 integrations along one short track. For gridding practice and channel inspection.')
        self.teaching_cube_note.setWordWrap(True)
        self.forms['cube'].addRow(self.teaching_cube_note)
        self.teaching_cube_note.hide()
        self.field('cube', 'override_cell', 'bool')
        self.field('cube', 'cell', 'number', (0.000001, 100000), value=0.5)
        self.field('cube', 'validate', 'bool', value=True)
        self.channel = QtWidgets.QSpinBox()
        self.channel.setRange(0, 100000000)
        self.forms['cube'].addRow('Channel index (zero-based)', self.channel)
        self.preview_button = self.button('cube', 'Show channel from saved cube', self.show_channel)
        self.cube_label = QtWidgets.QLabel()
        self.cube_label.setWordWrap(True)
        self.forms['cube'].addRow(self.cube_label)
        self.cube_plot = pg.PlotWidget()
        self.cube_plot.setMinimumHeight(240)
        self.cube_plot.setLabel('bottom', 'Cube X pixel')
        self.cube_plot.setLabel('left', 'Cube Y pixel')
        self.cube_plot.setAspectLocked(True)
        self.cube_map = pg.ImageItem(axisOrder='row-major')
        self.cube_map.setLookupTable(pg.ColorMap([0, .55, 1], [(14, 22, 46), (35, 134, 170), (255, 235, 136)]).getLookupTable())
        self.cube_plot.addItem(self.cube_map)
        self.forms['cube'].addRow(self.cube_plot)
        self.cube_plot.hide()

    def values(self, page):
        result = {}
        for key, (widget, kind) in self.fields[page].items():
            if kind == 'bool':
                value = widget.isChecked()
            elif kind == 'choice':
                value = widget.currentText()
            elif kind in ('int', 'number', 'range', 'windows', 'components'):
                value = widget.value()
            elif kind == 'lines':
                value = widget.toPlainText().strip()
            else:
                value = widget.text().strip()
            result[key] = value
        return result

    def fill(self, page, values):
        for key, (widget, kind) in self.fields[page].items():
            if key not in values:
                continue
            value = values[key]
            widget.blockSignals(True)
            try:
                if kind == 'bool':
                    widget.setChecked(bool(value))
                elif kind == 'choice':
                    text = str(value)
                    if key == 'full_cabin':
                        text = next(label for label, setting in POINTING_MODELS.items() if setting is value)
                    widget.setCurrentText(text)
                elif kind in ('range', 'windows', 'components'):
                    widget.set_value(value)
                elif kind in ('int', 'number'):
                    widget.setValue(value)
                else:
                    text = json.dumps(value) if isinstance(value, list) else '' if value is None else str(value)
                    if kind == 'lines':
                        widget.setPlainText(text)
                    else:
                        widget.setText(text)
            finally:
                widget.blockSignals(False)

    def setup_values(self):
        options = self.values('pointing')
        setup = {key: value for key, value in options.items() if value != ''}
        setup['full_cabin'] = POINTING_MODELS[options['full_cabin']]
        if self.snapshot.get('project_settings', {}).get('tsys_root') and not options['tsys_root']:
            setup['tsys_root'] = None
        return setup

    def stage_values(self, page):
        options = self.values(page)
        hidden = set()
        sources = self.snapshot.get('calibration', {}).get('reference_sources')
        if sources == ['precomputed_tsys'] and options.get('gain_method') != 'cal_onoff_direct':
            hidden = {'n_t_cal', 'remove_crafts_cal'}
        return {key: options[key] for key in STAGE_PARAMS[page] if key in options and key not in hidden}

    def run_options(self):
        options = self.values('cube')
        return {'cell': options['cell'] if options['override_cell'] else None, 'validate': options['validate']}

    def project_arguments(self):
        options = self.values('project')
        args = {key: options[key] for key in ('project', 'root')}
        args['inputs'] = [line.strip() for line in options['inputs'].splitlines() if line.strip()]
        return args

    def extraction_arguments(self):
        options = self.values('extract')
        return dict(project=options['project'], inputs=[line.strip() for line in options['raw'].splitlines() if line.strip()],
                    scan=options['scan'], beams=[beam.strip() for beam in options['beams'].split(',') if beam.strip()],
                    dry_run=options['dry_run'])

    def catalog_command(self):
        choices = self.values('calibration')
        command = 'catalog ' + shlex.quote(choices['catalog'] or 'packaged')
        if choices['catalog_profile']:
            command += ' --profile ' + shlex.quote(choices['catalog_profile'])
        return command

    def copy_catalog_command(self):
        session = self.snapshot.get('path')
        lines = ['restore ' + shlex.quote(session)] if session else []
        lines.append(self.catalog_command())
        QtWidgets.QApplication.clipboard().setText('\n'.join(lines))

    def commands_for(self, page):
        session = self.snapshot.get('path')
        resume = ['restore ' + shlex.quote(session)] if session else []
        if page == 'project':
            form = self.values('project')
            if form['source_kind'] == 'Bundled example':
                return ['example ' + shlex.quote(form['root'] or '~/fish-example')]
            if form['source_kind'] == 'Saved session':
                return ['restore ' + shlex.quote(form['saved'] or '/path/to/fish_session.json')]
            args = self.project_arguments()
            return ['project ' + shlex.quote(args['project'] or '/path/to/observation'),
                    'file in ' + ' '.join(map(shlex.quote, args['inputs'] or ['org_spec/SCAN/DATE/*_N_*.fits']))
                    + ' --run-root ' + shlex.quote(args['root'] or '/path/to/run')]
        if page == 'extract':
            args = self.extraction_arguments()
            flags = ['fish-extract-cal', *(args['inputs'] or ['/path/to/raw_psrfits']),
                     '--project', args['project'] or '/path/to/observation']
            if args['scan']:
                flags += ['--scan', args['scan']]
            for beam in args['beams']:
                flags += ['--beam', beam]
            if args['dry_run']:
                flags.append('--dry-run')
            return [' '.join(map(shlex.quote, flags))]
        if page == 'pointing':
            return resume + [setting_command(key, val) for key, val in self.setup_values().items()] + ['go where']
        options = self.run_options() if page == 'cube' else {}
        lines = resume + [setting_command(key, val) for key, val in self.stage_values(page).items()]
        if page == 'calibration':
            lines.append('catalog')
        return lines + [stage_command(page, **options), 'wait', 'status'] + (['xy_map'] if page == 'cube' else [])

    def update_commands(self, *args):
        try:
            self.commands.setPlainText('\n'.join(self.commands_for(self.page)))
        except (ValueError, KeyError) as exc:
            self.commands.setPlainText(str(exc))
        self.command_heading.setText('Equivalent commands · ' + ('system terminal' if self.page == 'extract' else 'FISH prompt'))
        self.fields['cube']['cell'][0].setEnabled(self.fields['cube']['override_cell'][0].isChecked())
        table = self.fields['resample']
        gaussian = table['spectral_mode'][0].currentText() == 'gaussian'
        table['n_g'][0].setEnabled(gaussian)
        table['native_fwhm_chan'][0].setEnabled(gaussian)
        table['n_b'][0].setEnabled(not gaussian)
        for page in ('reference', 'calibration'):
            direct = self.fields[page]['gain_method'][0].currentText() == 'cal_onoff_direct'
            self.fields[page]['gain_sigma_mhz'][0].setEnabled(direct)
            self.fields[page]['cal_gain_model'][0].setEnabled(direct)
            self.fields[page]['n_t_cal'][0].setEnabled(direct or self.snapshot.get('calibration', {}).get('reference_sources') != ['precomputed_tsys'])
        source = self.fields['project']['source_kind'][0].currentText()
        visible = {'New observation': {'project', 'inputs', 'root'},
                   'Bundled example': {'root'}, 'Saved session': {'saved'}}[source]
        for key, row in self.field_rows['project'].items():
            shown = key == 'source_kind' or key in visible
            row.setVisible(shown)
            self.forms['project'].labelForField(row).setVisible(shown)
        if self.pages.currentRow() == 0:
            self.run.setText({'New observation':'Create session', 'Bundled example':'Create example',
                              'Saved session':'Open session'}[source])

    def page_changed(self, row):
        self.stack.setCurrentIndex(row)
        if self.page == 'extract':
            widget = self.fields['extract']['project'][0]
            if not widget.text():
                widget.setText(self.values('project')['project'])
        self.update_commands()
        self.update_controls()

    def select(self, page):
        self.pages.setCurrentRow([key for key, _ in PAGES].index(page))

    def send(self, action, **values):
        if self.worker.isRunning():
            return
        self.error_message = None
        self.request_kind = action
        self.worker.request = dict(op='workflow_' + action, **values)
        self.worker.start()
        self.update_controls()

    def refresh_state(self):
        self.send('status')

    def poll_job(self):
        if self.isVisible() and self.snapshot.get('job', {}).get('running'):
            self.refresh_state()

    def perform(self, apply_only=False):
        page = self.page
        try:
            if page == 'project':
                source = self.values('project')['source_kind']
                if source == 'Bundled example':
                    self.open_example()
                    return
                if source == 'Saved session':
                    self.open_saved()
                    return
                args = self.project_arguments()
                if not all(args.values()):
                    raise ValueError('Choose an observation folder, SCI input and new run folder')
                self.send('new_project', **args)
            elif page == 'extract':
                args = self.extraction_arguments()
                if not args['project'] or not args['inputs']:
                    raise ValueError('Choose the observation folder and raw PSRFITS input')
                self.send('extract', **args)
            elif page == 'pointing':
                self.send('pointing', settings_token=self.snapshot['settings_token'], settings=self.setup_values())
            else:
                options = self.run_options() if page == 'cube' else {}
                self.send('apply' if apply_only else 'run', settings_token=self.snapshot['settings_token'],
                          stage=page, settings=self.stage_values(page), **options)
        except (ValueError, KeyError) as exc:
            self.show_error(str(exc))

    def open_example(self):
        root = self.values('project')['root']
        if root:
            self.send('example', root=root)
        else:
            self.show_error('Choose a new run folder')

    def open_saved(self):
        path = self.values('project')['saved']
        if path:
            self.send('open', path=path)
        else:
            self.show_error('Select a session JSON file')

    def load_catalog(self):
        choices = self.values('calibration')
        if not self.snapshot.get('path') or self.snapshot.get('pointing_pending'):
            self.show_error('Prepare pointing first')
        elif self.snapshot.get('job', {}).get('running'):
            self.show_error('Wait for the running stage before loading a catalogue')
        else:
            self.send('catalog', path=choices['catalog'] or 'packaged',
                      profile=choices['catalog_profile'] or None, settings_token=self.snapshot['settings_token'])

    def show_channel(self):
        self.send('cube_image', channel=self.channel.value())

    def show_error(self, message):
        self.error_message = message
        self.update_controls()

    def receive(self, response):
        previous = self.snapshot
        action = self.request_kind
        state = response['state']
        self.snapshot = state
        sources = state.get('calibration', {}).get('reference_sources', [])
        labels = {'extracted_psrfits_cal': 'Extracted PSRFITS CAL (CRAFTS timing)',
                  'precomputed_tsys': 'Precomputed Tsys FITS',
                  'unconfigured': 'Reference input needed'}
        names = ' / '.join(labels[source] for source in sources if source in labels)
        self.reference_notes['reference'].setText(f'Reference input · {names}' if names else '')
        method = state.get('params', {}).get('gain_method', 'sci_tsys_gain_transfer')
        direct = method == 'cal_onoff_direct'
        description = 'Direct CAL gain: smooth(ON−OFF)/smooth(Tcal); CAL-OFF science rows' if direct else 'SCI/Tsys gain transfer (log-polynomial)'
        if direct:
            description += ' · Final curve: ' + state.get('params', {}).get('cal_gain_model', 'interpolate')
        self.reference_notes['calibration'].setText(f'{description} · {names}')
        use_precomputed = sources == ['precomputed_tsys']
        for page in self.reference_notes:
            self.fields[page]['n_t_cal'][0].setEnabled(not use_precomputed or direct)
        self.fields['reference']['remove_crafts_cal'][0].setEnabled(not use_precomputed)
        self.teaching_cube_note.setVisible(bool(state.get('teaching_example')))
        if (state.get('path'), state.get('cube_cell_arcmin')) != (
                previous.get('path'), previous.get('cube_cell_arcmin')):
            self.cube_map.clear()
            self.cube_plot.hide()
            self.cube_label.clear()
            self.channel.setMaximum(100000000)
        changed = (state.get('path'), state.get('settings_token')) != (previous.get('path'), previous.get('settings_token'))
        if state.get('path') and (changed or action in ('new_project', 'pointing', 'open', 'example', 'apply', 'catalog')):
            self.session_heading.setText(state['path'])
            opened = state.get('path') != previous.get('path') or action in ('new_project', 'open', 'example')
            self.fill('pointing', state['project_settings'])
            changed_params = {key: value for key, value in state['params'].items()
                              if opened or previous.get('params', {}).get(key) != value}
            for stage in STAGE_COMMANDS:
                self.fill(stage, changed_params)
            if opened or action == 'catalog' or state['catalog'] != previous.get('catalog'):
                self.fill('calibration', {'catalog': state['catalog'], 'catalog_profile': state['catalog_profile']})
            cell = state['cube_cell_arcmin']
            cell_values = {'override_cell': cell is not None}
            if cell is not None:
                cell_values['cell'] = cell
            self.fill('cube', cell_values)
        if state.get('pointing_pending') and action in ('new_project', 'open'):
            self.select('pointing')
        elif action in ('open', 'example', 'pointing'):
            self.select('reference')
        if action in ('open', 'example', 'pointing', 'apply', 'catalog', 'run') and state.get('path') and not state.get('pointing_pending'):
            if changed or action != 'run':
                self.viewer.open_workflow_session(state['path'])
        if state.get('cube'):
            cube = state['cube']
            data = response['data']['cube_channel']
            finite = data[np.isfinite(data)]
            if len(finite):
                limits = np.percentile(finite, [2, 98])
                if limits[0] == limits[1]:
                    limits = [limits[0] - 1, limits[1] + 1]
            else:
                limits = [0, 1]
            self.channel.setMaximum(cube['channels'] - 1)
            self.cube_map.setImage(data, autoLevels=False, levels=limits)
            stride = cube['stride']
            self.cube_map.setRect(-stride / 2, -stride / 2, data.shape[1] * stride, data.shape[0] * stride)
            self.cube_plot.show()
            self.cube_plot.autoRange()
            label = (f"Channel {cube['channel']} · {cube['velocity_kms']:.2f} km/s (LSRK)"
                     f" · Display: {limits[0]:.3g} to {limits[1]:.3g} K")
            if stride > 1:
                label += f' · display samples every {stride} pixels'
            self.cube_label.setText(label)
            self.cube_label.setToolTip(cube['path'])
            if self.page == 'cube':
                self.stack.currentWidget().ensureWidgetVisible(self.cube_plot)
        if state.get('extraction'):
            result = state['extraction']
            report = ('PSRFITS · CRAFTS high-cadence timing assumed\n'
                      f"{result['files']} input files; {result['ignored']} other FITS ignored.\n"
                      + '\n'.join(result['examples']))
            if 'completed' in result:
                report += f"\n{result['completed']} extracted; {result['reused']} reused."
            self.log.setPlainText(report)
            self.log.show()
        elif action == 'apply':
            self.log.clear()
            self.log.hide()
        elif state.get('message'):
            self.log.setPlainText(state['message'])
            self.log.show()
        self.update_commands()
        self.update_controls()

    def update_controls(self):
        busy = self.worker.isRunning()
        page = self.page
        ready = bool(self.snapshot.get('path') and not self.snapshot.get('pointing_pending'))
        job = self.snapshot.get('job', {})
        allowed = page in ('project', 'extract') or (
            page == 'pointing' and self.snapshot.get('pointing_pending')
        ) or (ready and page in STAGE_COMMANDS and not self.snapshot.get('preview_only') and
              not (page == 'cube' and self.snapshot.get('omit_gridding')))
        self.run.setEnabled(not busy and bool(allowed) and not job.get('running'))
        project_title = {'New observation': 'Create session', 'Bundled example': 'Create example',
                         'Saved session': 'Open session'}[self.values('project')['source_kind']]
        titles = dict(project=project_title, extract='Plan / extract CAL', pointing='Calculate pointing',
                      reference='Run Tsys calibration', calibration='Run calibration', baseline='Run baseline',
                      resample='Save spectral table', cube='Build cube')
        self.run.setText(titles[page])
        self.apply.setVisible(page in STAGE_COMMANDS and page != 'cube')
        self.apply.setEnabled(ready and not busy and not job.get('running'))
        self.refresh.setEnabled(not busy)
        for form_page, button in self.edit_actions:
            button.setEnabled(not busy and not job.get('running') and (form_page == 'project' or ready))
        self.preview_button.setEnabled(ready and not busy and not self.snapshot.get('omit_gridding')
                                       and not (job.get('stage') == 'cube' and job.get('running')))
        if busy:
            self.message.setText('Working on the data host…')
        elif self.error_message:
            self.message.setText(self.error_message)
        elif job.get('running'):
            phase = job.get('phase', 'running')
            progress = f" · {job['completed']}/{job['total']}" if 'completed' in job and 'total' in job else ''
            self.message.setText(f"{job['stage']} · {phase}{progress}")
        elif self.request_kind == 'apply':
            self.message.setText('Settings saved. The spectrum viewer is refreshing.')
        elif job:
            outcome = 'Complete' if job.get('complete') else 'Job stopped or failed'
            detail = job['path'] if job.get('complete') else job.get('error', job['log'])
            if job.get('validation', {}).get('passed'):
                detail = f"Validation passed · max {job['validation']['direct_merge_max_K']:.3g} K · " + detail
            self.message.setText(f"{outcome}: {job['stage']} · " + detail)
        elif self.snapshot.get('omit_gridding') and page == 'cube':
            self.message.setText('Gridding is disabled for this observation configuration.')
        elif ready:
            self.message.setText('Ready. Run the selected stage using the saved session.')
        elif self.snapshot.get('pointing_pending'):
            self.message.setText('Set project options and calculate pointing.')
        else:
            self.message.setText('Create or open a session to run the spectral stages.')

    def closeEvent(self, event):
        if self.worker.isRunning():
            self.message.setText('Wait for the current request to finish.')
            event.ignore()
        else:
            event.accept()

    def shutdown(self):
        if self.worker.isRunning():
            return False
        self.poll.stop()
        self.worker.shutdown()
        return True
