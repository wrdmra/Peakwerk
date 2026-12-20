from pathlib import Path
from PySide6 import QtWidgets
from peakwerk.cif.view import CifView


def cif(path,extra=False):
    text='''data_test
_cell_length_a 20
_cell_length_b 20
_cell_length_c 20
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C .1 .1 .1
C2 C .175 .1 .1
O1 O .21 .16 .1
C3 C .1 .1 .175
'''
    if extra: text+='N1 N .175 .1 .175\n'
    path.write_text(text,encoding='utf-8'); return path


def test_partial_dialog(tmp_path):
    app=QtWidgets.QApplication.instance() or QtWidgets.QApplication([])
    v=CifView(); v.open_path(cif(tmp_path/'a.cif'))
    v.rmsd_dialog(cif(tmp_path/'b.cif',True))
    d=v._rmsd_dialog; d.mode.setCurrentIndex(1); d.automatic()
    assert 'Teilgerüst' in d.info.text() and d.result.unmatched_b==1
    assert d.table.rowCount()==4
    d.manual(); assert d.result.rmsd<1e-8
    d.close(); v.close()
