#!/usr/bin/env python

import gzip
from io import StringIO
import math
import os
import pickle
import struct
import unittest

import gemmi
from common import full_path, get_path_for_tempfile, numpy
try:
    from Bio import PDB
except ImportError:
    PDB = None

def is_written_to_pdb(line, via_cif):
    if line[:6] in ['COMPND', 'SOURCE', 'MDLTYP', 'AUTHOR', 'REVDAT', 'JRNL  ',
                    'HETNAM', 'FORMUL',
                    'SITE  ', 'MASTER', 'CONECT']:
        return False
    # ORIGX is written only if it is a non-identity matrix
    # SCALE is written only if it is non-default
    if line[:5] in ['ORIGX', 'SCALE']:
        return False
    # REMARK 290 is generated (for crystal structures)
    if line[:6] == 'REMARK' and via_cif and line[7:10] not in ['  2', '290',
                                                               '350']:
        return False
    return True

# REMARK 3 and 200/230/240 written from Structure.meta when the structure
# has no raw remarks (e.g. read from mmCIF); they are not the original lines.
def is_remark_from_meta(line):
    return line[:10] in ['REMARK   3', 'REMARK 200', 'REMARK 230', 'REMARK 240']

# $ zgrep -P '(^HEADER|CRYST1|SSBOND|ATOM.*SG)' pdb5cfg.ent.gz
SSBOND_FRAGMENT = """\
HEADER    LYASE                                   08-JUL-15   5CFG              
SSBOND   1 CYS A  138    CYS A  138                          1555   2555  2.48  
CRYST1   86.530   45.120   77.980  90.00 105.15  90.00 C 1 2 1       4          
ATOM    166  SG  CYS A  65      17.771 -16.223 -10.059  1.00 39.15           S  
ATOM    396  SG  CYS A  93      10.163 -20.624 -11.577  1.00 25.81           S  
ATOM    444  SG  CYS A  99      12.757 -34.484  -2.237  1.00 44.66           S  
ATOM    744  SG  CYS A 138       0.524 -16.872  -1.123  1.00 38.43           S  
ATOM   1309  SG  CYS A 208      10.668 -20.500 -14.891  1.00 25.60           S  
ATOM   2024  SG  CYS A 296      14.668  -4.407 -16.359  1.00 25.70           S  
ATOM   2128  SG  CYS A 310      24.141 -22.158 -17.213  1.00 20.07           S  
"""  # noqa: W291 - trailing whitespace

SHORT_SSBOND = """\
SSBOND   1 CYS A    6    CYS A   11
ATOM     37  SG  CYS A   6      38.416  25.985  18.085  1.00 14.07  16       S
ATOM     69  SG  CYS A  11      36.989  25.994  19.570  1.00 14.23  16       S
"""

# asym C holds only a water; the assembly lists asym A,B,C (as in 1AK5)
ASSEMBLY_WITH_WATER_ASYM = """\
data_test
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . GLY A 1 1 ? 0.0 0.0 0.0 1.0 10.0 1 A 1
ATOM 2 C CA . GLY A 1 2 ? 3.8 0.0 0.0 1.0 10.0 2 A 1
ATOM 3 C CA . GLY B 2 1 ? 0.0 3.8 0.0 1.0 10.0 1 B 1
ATOM 4 C CA . GLY B 2 2 ? 3.8 3.8 0.0 1.0 10.0 2 B 1
HETATM 5 O O . HOH C 3 3 ? 9.0 9.0 9.0 1.0 20.0 101 A 1
#
loop_
_pdbx_struct_assembly.id
_pdbx_struct_assembly.details
_pdbx_struct_assembly.method_details
_pdbx_struct_assembly.oligomeric_details
_pdbx_struct_assembly.oligomeric_count
1 'author_and_software_defined_assembly' PISA dimeric 2
#
loop_
_pdbx_struct_assembly_gen.assembly_id
_pdbx_struct_assembly_gen.oper_expression
_pdbx_struct_assembly_gen.asym_id_list
1 1,2 A,B,C
#
loop_
_pdbx_struct_oper_list.id
_pdbx_struct_oper_list.type
_pdbx_struct_oper_list.matrix[1][1]
_pdbx_struct_oper_list.matrix[1][2]
_pdbx_struct_oper_list.matrix[1][3]
_pdbx_struct_oper_list.vector[1]
_pdbx_struct_oper_list.matrix[2][1]
_pdbx_struct_oper_list.matrix[2][2]
_pdbx_struct_oper_list.matrix[2][3]
_pdbx_struct_oper_list.vector[2]
_pdbx_struct_oper_list.matrix[3][1]
_pdbx_struct_oper_list.matrix[3][2]
_pdbx_struct_oper_list.matrix[3][3]
_pdbx_struct_oper_list.vector[3]
1 'identity operation' 1 0 0 0 0 1 0 0 0 0 1 0
2 'crystallographic symmetry operation' -1 0 0 10 0 1 0 0 0 0 -1 0
#
"""

# links without altloc to atoms that are present only in conformers A and B
LINK_TO_ALTLOCS = """\
LINK        ZN    ZN A 301                 NE2 HIS A  64     1555   1555  2.10
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  NE2AHIS A  64      12.100  10.000  10.000  0.60 20.00           N
ATOM      2  NE2BHIS A  64      12.600  10.000  10.000  0.40 20.00           N
HETATM    3 ZN    ZN A 301      10.000  10.000  10.000  1.00 20.00          ZN
"""

SSBOND_TO_ALTLOCS = """\
SSBOND   1 CYS A    5    CYS A   20                          1555   1555  2.04
CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1
ATOM      1  SG ACYS A   5      10.000  10.000  10.000  0.70 20.00           S
ATOM      2  SG BCYS A   5      10.000  11.600  11.600  0.30 20.00           S
ATOM      3  SG  CYS A  20      12.040  10.000  10.000  1.00 20.00           S
"""

# fragment of $CCP4/examples/toxd/toxd_mod_p1.pdb without chain names
BLANK_CHAIN_FRAGMENT = """\
CRYST1   50.000   50.00    50.00   90.00  90.00   90.00
ATOM      1  N   GLN     1      16.207  -7.425   8.244  1.00 35.23
ATOM      2  CA  GLN     1      16.175  -6.019   8.805  1.00 35.13
ATOM      3  C   GLN     1      14.890  -5.752   9.585  1.00 33.49
ATOM      4  O   GLN     1      14.563  -6.517  10.541  1.00 35.33
ATOM      5  N   PRO     2      14.235  -4.626   9.270  1.00 30.05
ATOM      6  CA  PRO     2      12.967  -4.255   9.939  1.00 26.63
ATOM      7  C   PRO     2      11.955  -5.328   9.522  1.00 24.15
ATOM      8  O   PRO     2      12.217  -6.028   8.540  1.00 22.83
ATOM      9  CB  PRO     2      12.617  -2.895   9.427  1.00 26.18
ATOM     10  CG  PRO     2      13.342  -2.761   8.127  1.00 28.07
ATOM     11  CD  PRO     2      14.574  -3.663   8.212  1.00 29.12
ATOM     12  N   ARG     3      10.892  -5.446  10.311  1.00 21.86
ATOM     13  CA  ARG     3       9.875  -6.426  10.119  1.00 19.82
"""

# from https://github.com/project-gemmi/gemmi/issues/37
AMBER_FRAGMENT = """\
ATOM      7  CB  VAL     1     -14.375 -11.856  27.866  1.00  0.00
ATOM      8  HB  VAL     1     -14.217 -11.118  27.080  1.00  0.00
ATOM      9  CG1 VAL     1     -13.033 -12.232  28.471  1.00  0.00
ATOM     10 HG11 VAL     1     -12.398 -12.673  27.702  1.00  0.00
"""

FRAGMENT_WITH_HG = """\
HETATM 4406 HG    HG P 693      28.820  31.751  40.919  0.20 25.99
HETATM 4407 HG1   HG P 694      27.455  32.086  39.686  0.20 35.18
"""

TRJCONV_FRAGMENT = """\
ATOM  12609 5C'N NPH  6378     421.300 400.390 491.570  1.00  0.00
ATOM  12610 1HN5 NPH  6378     422.020 400.650 490.790  1.00  0.00
ATOM  12611 2HN5 NPH  6378     420.490 399.940 490.980  1.00  0.00
ATOM  12612 5O'N NPH  6378     421.940 399.470 492.410  1.00  0.00
ATOM  12613  PN  NPH  6378     422.280 397.980 491.900  1.00  0.00
ATOM  12614 1OPN NPH  6378     422.690 397.240 493.120  1.00  0.00
ATOM  12615 2OPN NPH  6378     423.260 398.170 490.810  1.00  0.00
ATOM  12616  O3P NPH  6378     420.850 397.490 491.350  1.00  0.00
"""


# from $CCP4/examples/data/insulin.pdb
UNORDERED_ALTLOC_FRAGMENT = """\
ATOM     54  CB  THR A   8      21.486  49.557  34.680  1.00 17.33           C  
ANISOU   54  CB  THR A   8     2677   1737   2168   -147    348    -77       C  
ATOM     55  N  ASER A   9      22.340  46.718  36.111  0.50 15.13           N  
ANISOU   55  N  ASER A   9     2397   1624   1726    -74    278    -66       N  
ATOM     56  CA ASER A   9      22.426  45.878  37.287  0.50 14.83           C  
ANISOU   56  CA ASER A   9     2219   1729   1687    -83    202    -92       C  
ATOM     57  C  ASER A   9      23.045  44.544  36.849  0.50 13.99           C  
ANISOU   57  C  ASER A   9     2072   1701   1540   -107    221    -92       C  
ATOM     58  O  ASER A   9      23.264  44.329  35.667  0.50 13.72           O  
ANISOU   58  O  ASER A   9     2090   1725   1397   -111    331    -63       O  
ATOM     59  CB ASER A   9      21.034  45.674  37.848  0.50 15.28           C  
ANISOU   59  CB ASER A   9     2236   1828   1740      0    251   -242       C  
ATOM     60  OG ASER A   9      20.347  46.901  38.012  0.50 19.98           O  
ANISOU   60  OG ASER A   9     2799   2271   2521    150    548     90       O  
ATOM     61  N  BSER A   9      22.313  46.728  36.138  0.50 14.71           N  
ANISOU   61  N  BSER A   9     2322   1562   1703    -78    282    -86       N  
ATOM     62  CA BSER A   9      22.511  45.877  37.303  0.50 14.08           C  
ANISOU   62  CA BSER A   9     2078   1645   1625   -106    203   -118       C  
ATOM     63  C  BSER A   9      22.951  44.499  36.837  0.50 13.55           C  
ANISOU   63  C  BSER A   9     1971   1640   1538   -117    232   -119       C  
ATOM     64  O  BSER A   9      22.899  44.194  35.639  0.50 12.89           O  
ANISOU   64  O  BSER A   9     1807   1651   1438    -89    415    -90       O  
ATOM     65  CB BSER A   9      21.244  45.783  38.133  0.50 14.46           C  
ANISOU   65  CB BSER A   9     1987   1655   1851    -61    227   -231       C  
ATOM     66  OG BSER A   9      20.199  45.110  37.441  0.50 13.08           O  
ANISOU   66  OG BSER A   9     1812   1758   1398    -16    450     56       O  
ATOM     67  N   VAL A  10      23.342  43.662  37.798  1.00 13.44           N  
ANISOU   67  N   VAL A  10     2079   1653   1371   -123    133   -148       N  
"""  # noqa: W291 - trailing whitespace

# from https://cci.lbl.gov/hybrid_36/
HY36_EXAMPLE = b"""\
ATOM  99998  SD  MET L9999      48.231 -64.383  -9.257  1.00 11.54           S
ATOM  99999  CE  MET L9999      49.398 -63.242 -10.211  1.00 14.60           C
ATOM  A0000  N   VAL LA000      52.228 -67.689 -12.196  1.00  8.76           N
ATOM  A0001  CA  VAL LA000      53.657 -67.774 -12.458  1.00  3.40           C
"""

# from 1keb.pdb
TER_EXAMPLE = """\
ATOM   1643  OXT ALA B 108      -2.885   7.940  32.034  1.00 44.47           O  
TER    1644      ALA B 108                                                      
HETATM 1645 CU    CU A 109       3.422  -7.286  12.794  1.00 20.53          CU  
HETATM 1646 CU    CU B 109       3.446  18.122   8.201  1.00 15.05          CU  
"""  # noqa: W291 - trailing whitespace

def read_lines_and_remove(path):
    with open(path) as f:
        out_lines = f.readlines()
    os.remove(path)
    return out_lines


# refinement shells and restraints, which are not part of the PDB-style
# metadata read from _refine
REFINE_DETAILS = """\
data_refine_details
_entry.id DETAILS
_cell.length_a 10.0
_cell.length_b 10.0
_cell.length_c 10.0
_cell.angle_alpha 90
_cell.angle_beta 90
_cell.angle_gamma 90
_symmetry.space_group_name_H-M 'P 1'
loop_
_entity.id
_entity.type
1 polymer
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . GLY A 1 1 0.0 0.0 0.0 1.0 10.0 1 A 1
ATOM 2 C CA . GLY A 1 1 1.0 0.0 0.0 1.0 10.0 1 A 1
#
_refine.entry_id DETAILS
_refine.pdbx_refine_id 'X-RAY DIFFRACTION'
_refine.ls_d_res_high 2.0
_refine.ls_d_res_low 3.0
#
_refine_analyze.entry_id DETAILS
_refine_analyze.pdbx_refine_id 'X-RAY DIFFRACTION'
_refine_analyze.Luzzati_coordinate_error_obs 0.25
#
loop_
_refine_ls_restr.pdbx_refine_id
_refine_ls_restr.type
_refine_ls_restr.number
_refine_ls_restr.weight
_refine_ls_restr.pdbx_restraint_function
_refine_ls_restr.dev_ideal
'X-RAY DIFFRACTION' r_bond_refined_d 1200 0.02 ? 0.015
'X-RAY DIFFRACTION' r_angle_refined_deg 1800 2.0 SINUSOIDAL 1.5
#
loop_
_refine_ls_shell.pdbx_refine_id
_refine_ls_shell.d_res_high
_refine_ls_shell.d_res_low
_refine_ls_shell.number_reflns_obs
_refine_ls_shell.number_reflns_R_work
_refine_ls_shell.number_reflns_R_free
_refine_ls_shell.R_factor_R_work
_refine_ls_shell.R_factor_R_free
'X-RAY DIFFRACTION' 2.0 2.5 550 500 50 0.21 0.25
'X-RAY DIFFRACTION' 2.5 3.0 660 600 60 0.19 0.22
#
"""


# P 21 21 21 with a link to a symmetry mate, generated by operation
# x+1/2,-y+1/2,-z (4th in the PDB numbering, 3rd in gemmi's)
def p212121_with_link():
    st = gemmi.read_pdb_string("""\
CRYST1   30.000   40.000   50.000  90.00  90.00  90.00 P 21 21 21
HETATM    1 ZN    ZN A 101       3.000   4.000   1.000  1.00 20.00          ZN
HETATM    2  O   HOH A 201     -10.000  16.000  -1.000  1.00 20.00           O
""")
    ch = st[0]['A']
    con = gemmi.Connection()
    con.name = 'metalc1'
    con.type = gemmi.ConnectionType.MetalC
    con.asu = gemmi.Asu.Different
    con.partner1 = gemmi.make_address(ch, ch[0], ch[0][0])
    con.partner2 = gemmi.make_address(ch, ch[1], ch[1][0])
    st.connections.append(con)
    return st


class TestMol(unittest.TestCase):
    def test_mmcif_dbref_without_alignment(self):
        source = '''
data_example
_entry.id EXMP
_entity.id 1
_entity.type polymer
_struct_asym.id A
_struct_asym.entity_id 1

loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA . GLY A 1 1 1.0 2.0 3.0 1.0 20.0 1 A 1

loop_
_struct_ref.id
_struct_ref.entity_id
_struct_ref.db_name
_struct_ref.db_code
_struct_ref.pdbx_db_accession
_struct_ref.pdbx_db_isoform
ref_a 1 PDB ALIGNED ACC_A .
ref_b 1 TEST 'LEGACY REF' 'ACC B' 2

loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.seq_align_end
_struct_ref_seq.db_align_beg
_struct_ref_seq.db_align_end
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
aln1 ref_a 1 1 3 3 1 1
'''
        block = gemmi.cif.read_string(source).sole_block()
        st = gemmi.make_structure_from_block(block)
        st.update_mmcif_block(block)
        for output in [block, st.make_mmcif_block(),
                       pickle.loads(pickle.dumps(st)).make_mmcif_block()]:
            lookup = {row.str(0): row.str(1)
                      for row in output.find('_struct_ref.', ['id', 'db_code'])}
            self.assertEqual(set(lookup.values()), {'ALIGNED', 'LEGACY REF'})
            self.assertEqual([lookup[id_] for id_ in output.find_values('_struct_ref_seq.ref_id')],
                             ['ALIGNED'])
        self.assertIn('ALIGNED', st.make_pdb_string())
        self.assertNotIn('LEGACY REF', st.make_pdb_string())

    def test_atom(self):
        atom = gemmi.Atom()
        atom.occ = 0.5
        atom.element = gemmi.Element('C')
        atom.name = "CA"
        atom.pos = (-3, 4.5, 0)
        self.assertEqual(atom.occ, 0.5)
        self.assertEqual(atom.element.name, 'C')
        self.assertEqual(atom.name, 'CA')
        self.assertEqual(atom.pos.tolist(), [-3, 4.5, 0])
        atom.pos = gemmi.Position(0, -2, 2.5)
        self.assertEqual(atom.pos.tolist(), [0, -2, 2.5])

    def test_residue(self):
        res = gemmi.Residue()
        self.assertEqual(res.label_seq, None)
        self.assertEqual(res.seqid.num, None)
        res.label_seq = 1
        self.assertEqual(res.label_seq, 1)
        res.seqid.num = 2
        self.assertEqual(res.seqid.num, 2)
        res.label_seq = None
        self.assertEqual(res.label_seq, None)
        res.seqid.num = None
        self.assertEqual(res.seqid.num, None)
        for name in ['HOH', 'hoh', 'DOD', 'h2o', 'H2O', 'WAT']:
            res.name = name
            self.assertTrue(res.is_water())
        for name in ['SO4', '', 'HO', 'hoho', 'oho']:
            res.name = name
            self.assertFalse(res.is_water())

    def test_read_5i55(self):
        cell = gemmi.read_structure(full_path('5i55.cif')).cell
        self.assertAlmostEqual(cell.a, 29.46)
        self.assertAlmostEqual(cell.b, 10.51)
        self.assertAlmostEqual(cell.c, 29.71)
        self.assertEqual(cell.alpha, 90)
        self.assertAlmostEqual(cell.beta, 111.98)
        self.assertEqual(cell.gamma, 90)

    def test_read_5i55_again(self):
        block = gemmi.cif.read(full_path('5i55.cif'))[0]
        st = gemmi.make_structure_from_block(block)
        self.assertEqual(st.info['_entry.id'], '5I55')

        center = st[0].calculate_center_of_mass()
        # PyMOL>print cmd.centerofmass()
        pymol_ctr = [15.468438991742687, 4.8312495347721045, 20.607400844016833]
        self.assertTrue(center.dist(gemmi.Position(*pymol_ctr)) < 1e-7)

        chain, = st[0]
        a, b, c, d = chain.subchains()
        ent_a = st.get_entity_of(a)
        self.assertEqual(ent_a.name, '1')
        self.assertEqual(ent_a.entity_type, gemmi.EntityType.Polymer)
        self.assertEqual(ent_a.polymer_type, gemmi.PolymerType.PeptideL)
        ent_b = st.get_entity_of(b)
        self.assertEqual(ent_b.entity_type, gemmi.EntityType.NonPolymer)
        self.assertEqual(ent_b.polymer_type, gemmi.PolymerType.Unknown)
        ent_d = st.get_entity('4')
        self.assertEqual(ent_d.subchains, ['D'])
        self.assertEqual(ent_d.entity_type, gemmi.EntityType.Water)
        self.assertEqual(ent_d.polymer_type, gemmi.PolymerType.Unknown)

        output_block = st.make_mmcif_document().sole_block()
        cnames = block.get_mmcif_category_names()
        cnames_out = [name for name in output_block.get_mmcif_category_names()
                      if len(output_block.find_mmcif_category(name)) > 0]
        common_categories = [name for name in cnames_out if name in cnames]
        common_categories.sort()
        cc = ['_atom_site.', '_atom_type.', '_audit_author.',
              '_cell.', '_chem_comp.',
              '_diffrn.', '_diffrn_detector.', '_diffrn_radiation.',
              '_diffrn_source.',
              '_entity.', '_entity_poly.', '_entity_poly_seq.', '_entry.',
              '_exptl.', '_exptl_crystal.', '_pdbx_database_status.',
              '_pdbx_struct_assembly.', '_pdbx_struct_assembly_gen.',
              '_pdbx_struct_mod_residue.',
              '_pdbx_struct_oper_list.', '_refine.', '_refine_ls_restr.',
              '_refine_ls_shell.', '_reflns.', '_software.',
              '_struct.', '_struct_asym.', '_struct_conf.',
              '_struct_conf_type.', '_struct_conn.', '_struct_conn_type.',
              '_struct_keywords.', '_struct_ref.', '_struct_ref_seq.',
              '_struct_site.', '_struct_site_gen.',
              '_symmetry.']
        self.assertEqual(common_categories, cc)
        mismatching = {'_struct_conf.id', '_chem_comp.type',
                       '_refine.ls_number_reflns_R_work',
                       '_refine_ls_shell.number_reflns_obs'}
        for name in common_categories:
            cat_in = block.get_mmcif_category(name)
            cat_out = output_block.get_mmcif_category(name)
            for tag, values_out in cat_out.items():
                if tag == 'ccp4_link_id':
                    continue
                values_in = cat_in[tag]
                self.assertEqual(len(values_in), len(values_out))
                for (a, b) in zip(values_in, values_out):
                    try:
                        if a == b or abs(float(a) - float(b)) < 2e-4:
                            continue
                    except (ValueError, TypeError):
                        pass
                    self.assertTrue(name+tag in mismatching, name+tag)
        # added: the list of symmetry operations that symmetry codes refer to
        for name_out in cnames_out:
            if name_out != '_symmetry_equiv.':
                self.assertTrue(name_out in cnames)

    def test_refinement_shells_and_restraints(self):
        block = gemmi.cif.read_string(REFINE_DETAILS)[0]
        st = gemmi.make_structure_from_block(block)
        self.assertEqual(len(st), 1)  # update_mmcif_block() needs a model
        ref = st.meta.refinement[0]
        self.assertEqual(ref.luzzati_error, 0.25)
        self.assertEqual([r.name for r in ref.restr_stats],
                         ['r_bond_refined_d', 'r_angle_refined_deg'])
        self.assertEqual([r.count for r in ref.restr_stats], [1200, 1800])
        self.assertEqual([r.weight for r in ref.restr_stats], [0.02, 2.0])
        self.assertEqual([r.function for r in ref.restr_stats], ['', 'SINUSOIDAL'])
        self.assertEqual([r.dev_ideal for r in ref.restr_stats], [0.015, 1.5])
        self.assertEqual(len(ref.bins), 2)
        self.assertEqual([(b.resolution_high, b.resolution_low) for b in ref.bins],
                         [(2.0, 2.5), (2.5, 3.0)])
        self.assertEqual([b.reflection_count for b in ref.bins], [550, 660])
        self.assertEqual([b.work_set_count for b in ref.bins], [500, 600])
        self.assertEqual([b.rfree_set_count for b in ref.bins], [50, 60])
        self.assertEqual([b.r_work for b in ref.bins], [0.21, 0.19])
        self.assertEqual([b.r_free for b in ref.bins], [0.25, 0.22])
        self.assertTrue(math.isnan(ref.bins[0].r_all))
        # update_mmcif_block() rewrites these categories from the Structure,
        # so they must not be lost (#411)
        st.update_mmcif_block(block)
        shells = block.get_mmcif_category('_refine_ls_shell.')
        self.assertEqual([float(x) for x in shells['d_res_high']], [2.0, 2.5])
        self.assertEqual(shells['number_reflns_R_work'], ['500', '600'])
        self.assertEqual(shells['R_factor_R_free'], ['0.25', '0.22'])
        restr = block.get_mmcif_category('_refine_ls_restr.')
        self.assertEqual(restr['type'], ['r_bond_refined_d', 'r_angle_refined_deg'])
        self.assertEqual(restr['number'], ['1200', '1800'])
        analyze = block.get_mmcif_category('_refine_analyze.')
        self.assertEqual(analyze['Luzzati_coordinate_error_obs'], ['0.25'])

    def test_5i55_predefined_removals(self, clear_entities=False):
        st = gemmi.read_structure(full_path('5i55.cif'))
        if clear_entities:
            self.assertEqual(len(st.entities), 4)
            st.entities = gemmi.EntityList()
            self.assertEqual(len(st.entities), 0)
        lys12 = st[0]['A']['12']['LYS']
        count_b = sum(a.altloc == 'B' for a in lys12)
        model = st[0]
        # one author-chain and 4 label-chains: AA, 2 x ligand, waters
        self.assertEqual(len(model), 1)
        self.assertEqual(len(model.subchains()), 4)
        n_waters = len(model.get_subchain('D'))
        n_sites = model.count_atom_sites()
        occ_sum = model.count_occupancies()
        self.assertEqual(n_sites, occ_sum + count_b)
        st.remove_waters()
        self.assertEqual(len(model.subchains()), 3)
        self.assertEqual(model.count_atom_sites(), n_sites - n_waters)
        self.assertEqual(model.count_occupancies(), occ_sum - n_waters)
        st.remove_empty_chains()
        self.assertEqual(len(model.subchains()), 3)
        n_res = len(model['A'])
        st.remove_ligands_and_waters()
        self.assertEqual(len(model['A']), n_res - 2)
        mse = model['A'][0]
        self.assertEqual(len(mse), 8)
        mse.trim_to_alanine()
        self.assertEqual([a.name for a in mse], ['N', 'CA', 'C', 'O', 'CB'])
        model['A'].trim_to_alanine()
        # ALA has 5 atoms, except the last one which has OXT (hence +1)
        expected_count = sum(4 + (r.name != 'GLY') for r in model['A']) + 1
        self.assertEqual(model.count_occupancies(), expected_count)
        st.remove_alternative_conformations()
        self.assertEqual(model.count_occupancies(), expected_count - 5/2.)
        self.assertTrue(not any(a.has_altloc() for a in lys12))

    def test_5i55_predefined_removals2(self):
        self.test_5i55_predefined_removals(clear_entities=True)

    def test_rnase_predefined_removals(self, add_entities=False):
        st = gemmi.read_structure(full_path('rnase_frag.pdb'))
        if add_entities:
            self.assertEqual(len(st.entities), 0)
            st.add_entity_types()
            st.assign_subchains()
            st.ensure_entities()
            self.assertEqual(len(st.entities), 4)
        model = st[0]
        nres_a = len(model['A'])
        nres_b = len(model['B'])
        st.add_entity_types()
        st.remove_ligands_and_waters()  # removes SO4 from each chain
        self.assertEqual(len(model['A']), nres_a - 1)
        self.assertEqual(len(model['B']), nres_b - 1)
        self.assertEqual(len(model['W']), 0)
        self.assertEqual(len(model), 3)
        st.remove_empty_chains()
        self.assertEqual(len(model), 2)

    def test_rnase_predefined_removals2(self):
        self.test_rnase_predefined_removals(add_entities=True)

    def test_3dg1(self):
        st = gemmi.read_structure(full_path('3dg1_final.cif'))
        self.assertEqual(st.info['_entry.id'], '3DG1')
        self.assertEqual(len(st[0]), 1)
        chain = st[0]['A']
        for res in chain[-2:]:
            self.assertEqual(res.name, 'HOH')
        for res in chain:
            for atom in res:
                n_images = st.cell.is_special_position(atom.pos)
                self.assertEqual(atom.occ * (n_images + 1), 1.0)

    def test_3wup(self):
        st = gemmi.read_structure(full_path('3wup.json.gz'))
        self.assertEqual(st.info['_entry.id'], '3WUP')
        model = st[0]
        self.assertEqual(len(model), 1)
        self.assertEqual(len(st.assemblies), 2)

        special_count = 0
        for res in st[0]['A'].get_ligands():
            for atom in res:
                n_images = st.cell.is_special_position(atom.pos)
                if n_images:
                    special_count += 1
                    self.assertEqual(round(atom.occ, 6), 0.33)
        self.assertEqual(special_count, 2)

        site_count = model.count_atom_sites()
        self.assertEqual(site_count, 279)
        how = gemmi.HowToNameCopiedChain.Short
        a1 = gemmi.make_assembly(st.assemblies[0], model, how)
        self.assertEqual(a1.count_atom_sites(), site_count)
        a2 = gemmi.make_assembly(st.assemblies[1], model, how)
        self.assertEqual(a2.count_atom_sites(), site_count * 3)
        gemmi.merge_atoms_in_expanded_model(a2, gemmi.UnitCell())
        # 3 atoms are on a 3-fold rotation axis
        self.assertEqual(a2.count_atom_sites(), (site_count - 3) * 3 + 3 * 1)

    def test_software_category(self):
        doc = gemmi.cif.read_file(full_path('3dg1_final.cif'))
        input_block = doc.sole_block()
        st = gemmi.make_structure_from_block(input_block)
        output_block = st.make_mmcif_document().sole_block()
        software = output_block.get_mmcif_category('_software')
        assert software['version'][0] is False
        software['version'][0] = None
        self.assertEqual(input_block.get_mmcif_category('_software'), software)

    def test_metadata_list_is_a_copy(self):
        st = gemmi.read_structure(full_path('5moo_header.pdb'))
        software = st.meta.software
        name = software[0].name
        item = gemmi.SoftwareItem()
        item.name = 'X'
        # the assignment frees the C++ vector that an older list referred to
        st.meta.software = [item]
        self.assertEqual([s.name for s in st.meta.software], ['X'])
        self.assertEqual(software[0].name, name)

    def test_5moo_header(self):
        st = gemmi.read_structure(full_path('5moo_header.pdb'))
        self.assertEqual([site.name for site in st.sites],
                         ['AC1', 'AC2', 'AC3'])
        self.assertEqual(st.sites[0].residue.res_id.name, 'CA')
        self.assertEqual(st.sites[0].residue.chain_name, 'A')
        self.assertEqual(st.sites[0].residue.res_id.seqid.num, 301)
        self.assertEqual(len(st.sites[0].members), 6)
        block = st.make_mmcif_document().sole_block()
        refine = block.get_mmcif_category('_refine')
        self.assertEqual(refine['ls_d_res_high'], ['1.44', '1.43'])
        self.assertEqual(refine['pdbx_starting_model'], ['4I8H'] * 2)
        self.assertEqual(list(block.find_values('_diffrn.ambient_temp')),
                         ['295', '295'])
        self.assertEqual(block.get_mmcif_category('_struct_site')[
                         'pdbx_auth_comp_id'], ['CA', 'WOT', 'SO4'])
        self.assertEqual(block.get_mmcif_category('_struct_site_gen')[
                         'site_id'][:3], ['AC1', 'AC1', 'AC1'])

    def test_remark_3_200_from_meta(self):
        # joint X-ray/neutron entry: two refinement and two data collection
        # blocks, written from Structure.meta when there are no raw remarks
        pdb_st = gemmi.read_structure(full_path('5moo_header.pdb'))
        doc = pdb_st.make_mmcif_document()
        st = gemmi.make_structure_from_block(doc.sole_block())
        self.assertEqual(len(st.raw_remarks), 0)
        st.add_model(gemmi.Model(1))
        lines = st.make_pdb_string().splitlines()
        remarks = [line for line in lines if line.startswith('REMARK')]
        self.assertTrue(all(len(line) == 80 for line in remarks))
        numbers = [int(line[7:10]) for line in remarks]
        self.assertEqual(numbers, sorted(numbers))
        self.assertLessEqual({3, 200, 230, 290}, set(numbers))
        meta = gemmi.read_pdb_string('\n'.join(lines)).meta
        self.assertEqual(len(meta.refinement), 2)
        for ref, orig in zip(meta.refinement, st.meta.refinement):
            for attr in ['resolution_high', 'resolution_low', 'completeness',
                         'r_all', 'r_work', 'r_free']:
                self.assertAlmostEqual(getattr(ref, attr), getattr(orig, attr),
                                       places=2)
            self.assertEqual(ref.reflection_count, orig.reflection_count)
            self.assertEqual(ref.rfree_set_count, orig.rfree_set_count)
        self.assertEqual([e.method for e in meta.experiments],
                         ['X-RAY DIFFRACTION', 'NEUTRON DIFFRACTION'])
        for exp, orig in zip(meta.experiments, st.meta.experiments):
            self.assertEqual(exp.unique_reflections, orig.unique_reflections)
            self.assertAlmostEqual(exp.reflections.r_merge,
                                   orig.reflections.r_merge, places=4)
        diffr = [c.diffractions[0] for c in meta.crystals]
        self.assertEqual([d.scattering_type for d in diffr], ['x-ray', 'neutron'])
        self.assertEqual([d.collection_date for d in diffr],
                         ['2016-02-19', '2016-07-22'])
        self.assertEqual([d.source for d in diffr],
                         ['SEALED TUBE', 'NUCLEAR REACTOR'])
        self.assertEqual([d.beamline for d in diffr], ['', 'BIODIFF'])
        def software(m):
            return sorted((s.name, s.version, s.classification.name)
                          for s in m.software)
        self.assertEqual(software(meta), software(st.meta))

    def test_remark_200_with_single_crystal(self):
        # 3dg1_final.cif: two _exptl rows, one crystal, no _reflns.pdbx_diffrn_id
        st = gemmi.read_structure(full_path('3dg1_final.cif'))
        self.assertEqual(len(st.meta.experiments), 2)
        self.assertEqual(len(st.meta.crystals), 1)
        meta = gemmi.read_pdb_string(st.make_pdb_string()).meta
        self.assertEqual([c.diffractions[0].temperature for c in meta.crystals],
                         [100, 100])
        self.assertEqual(meta.crystals[0].diffractions[0].monochromator,
                         'SI(111) MONOCHROMATOR')

    def test_struct_site_any_block_size(self):
        # _struct_site rows must not depend on the number of items
        # already in the block (vector re-allocation).
        st = gemmi.read_structure(full_path('5i55.cif'))
        groups = gemmi.MmcifOutputGroups(False, struct_site=True)
        for n in range(70):
            text = 'data_x\n' + ''.join('_dummy%d.a 1\n' % i for i in range(n))
            block = gemmi.cif.read_string(text)[0]
            st.update_mmcif_block(block, groups)
            self.assertEqual(list(block.find_values('_struct_site.id')),
                             ['AC1', 'AC2'], msg='%d items in block' % n)

    def test_struct_site_in_5i55(self):
        st = gemmi.read_structure(full_path('5i55.cif'))
        self.assertEqual([site.name for site in st.sites], ['AC1', 'AC2'])
        ac1, ac2 = st.sites
        self.assertEqual(ac1.evidence_code, 'Software')
        self.assertEqual(ac1.residue.res_id.name, 'MPD')
        self.assertEqual(ac1.residue.chain_name, 'A')
        self.assertEqual(ac1.residue.res_id.seqid.num, 101)
        self.assertEqual(ac1.residue_count, 2)
        self.assertEqual(len(ac1.members), 2)
        self.assertEqual(ac1.members[0].label_comp_id, 'VAL')
        self.assertEqual(ac1.members[0].auth.chain_name, 'A')
        self.assertEqual(ac1.members[0].auth.res_id.seqid.num, 4)
        self.assertEqual(ac2.members[-1].auth.res_id.name, 'HOH')
        self.assertEqual(ac2.members[-1].auth.chain_name, 'A')
        self.assertEqual(ac2.members[-1].auth.res_id.seqid.num, 205)
        self.assertEqual(ac2.members[-1].label_asym_id, 'D')
        self.assertEqual(ac2.members[-1].label_seq, None)

        block = st.make_mmcif_document().sole_block()
        self.assertEqual(block.get_mmcif_category(
            '_struct_site')['id'], ['AC1', 'AC2'])
        self.assertEqual(block.get_mmcif_category(
            '_struct_site_gen')['site_id'].count('AC2'), 7)

    def test_pdb_site_long_chain_name(self):
        # chain names that do not fit in the PDB format must not make
        # the SITE records overflow the line buffer
        st = gemmi.read_structure(full_path('5i55.cif'))
        for site in st.sites:
            for member in site.members:
                member.auth.chain_name = 'C' * 60
        lines = st.make_pdb_string().splitlines()
        site_lines = [line for line in lines if line.startswith('SITE ')]
        self.assertEqual(len(site_lines), 3)
        for line in site_lines:
            self.assertEqual(len(line), 80)

    def test_python_struct_site_api(self):
        st = gemmi.read_structure(full_path('5moo_header.pdb'))

        site = gemmi.StructSite()
        site.name = 'ZZ1'
        site.evidence_code = 'Software'
        site.residue = gemmi.AtomAddress('A', gemmi.SeqId('301'), 'CA', '')
        site.residue_count = 1
        site.details = 'demo site'

        member = gemmi.StructSite.Member()
        member.residue_num = 1
        member.auth = gemmi.AtomAddress('A', gemmi.SeqId('70'), 'GLU', '')
        site.members.append(member)

        self.assertIsInstance(st.sites, gemmi.StructSiteList)
        self.assertIsInstance(site.members, gemmi.StructSite.MemberList)
        self.assertEqual(repr(site), '<gemmi.StructSite ZZ1 with 1 members>')
        self.assertEqual(repr(member), '<gemmi.StructSite.Member #1 A/GLU 70/>')

        st.sites.append(site)
        self.assertEqual(st.sites[-1].name, 'ZZ1')
        self.assertEqual(st.sites[-1].members[0].auth.res_id.name, 'GLU')

        block = st.make_mmcif_block()
        self.assertEqual(list(block.find_values('_struct_site.id'))[-1], 'ZZ1')
        self.assertEqual(list(block.find_values(
            '_struct_site_gen.site_id')).count('ZZ1'), 1)

        block = st.make_mmcif_block(
            gemmi.MmcifOutputGroups(
                True, struct_site=False))
        self.assertEqual(list(block.find_values('_struct_site.id')), [])

    def check_1pfe(self, st):
        self.assertAlmostEqual(st.cell.a, 39.374)
        self.assertEqual(st.cell.gamma, 120)
        self.assertEqual(st.name, '1PFE')
        self.assertEqual(st.spacegroup_hm, 'P 63 2 2')
        self.assertEqual(st.info['_entry.id'], '1PFE')
        self.assertEqual(len(st), 1)
        self.assertEqual(len(st[0]), 2)
        label_to_auth_name = {sub.subchain_id(): ch.name for ch in st[0]
                              for sub in ch.subchains()}
        self.assertEqual(label_to_auth_name,
                         dict(A='A', B='B', C='A', D='B', E='B', F='A', G='B'))
        self.assertEqual(len(st[0]['A']['1']), 1)
        chain_a = st[0]['A']
        self.assertEqual(chain_a[0].label_seq, 1)
        self.assertEqual(chain_a['1'][0].seqid.num, 1)
        b3 = st[0]['B']['3']
        self.assertEqual(len(b3), 2)
        self.assertEqual(repr(b3[0]), repr(st[0]['B'][2]))
        self.assertEqual(b3[0].name, 'N2C')
        self.assertEqual(b3[-1].name, 'NCY')
        chain_c = st[0].get_subchain('C')
        self.assertEqual(len(chain_c), 1)
        res_cl = list(chain_c)[0]
        self.assertEqual(res_cl.name, 'CL')
        self.assertEqual(len(res_cl), 1)
        atom_cl = res_cl.find_atom('CL', '*')
        self.assertAlmostEqual(atom_cl.occ, 0.17)
        self.assertEqual(atom_cl.element.name, 'Cl')
        return st

    def test_previous_next_residue(self):
        st = gemmi.read_structure(full_path('1pfe.cif.gz'),
                                  merge_chain_parts=False)
        chain_b = st[0]['B']
        res = chain_b['6']['ALA']
        res = chain_b.next_residue(res)
        self.assertEqual(res.name, 'NCY')
        res = chain_b.next_residue(res)
        self.assertEqual(res.name, 'MVA')
        self.assertIsNone(chain_b.next_residue(res))
        res = chain_b.previous_residue(res)
        self.assertEqual(res.name, 'NCY')
        res = chain_b.previous_residue(res)
        self.assertEqual(res.name, 'ALA')
        res = chain_b.next_residue(chain_b['7']['N2C'])
        self.assertEqual(res.name, 'MVA')
        self.assertEqual(chain_b.previous_residue(res).name, 'NCY')
        self.assertIsNone(chain_b.previous_residue(chain_b[0]))

    def test_solved_by_and_starting_model_from_mmcif(self):
        st = gemmi.read_structure(full_path('1pfe.cif.gz'))
        self.assertEqual(st.meta.solved_by, 'MOLECULAR REPLACEMENT')
        self.assertEqual(st.meta.starting_model,
                         'TROSTIN A - (GCGTACGC)2 COMPLEX')
        # PDB -> mmCIF -> Structure (5moo has two refinements)
        st = gemmi.read_structure(full_path('5moo_header.pdb'))
        self.assertEqual(st.meta.solved_by, 'MOLECULAR REPLACEMENT')
        self.assertEqual(st.meta.starting_model, '4I8H')
        doc = st.make_mmcif_document()
        st2 = gemmi.make_structure_from_block(doc.sole_block())
        self.assertEqual(st2.meta.solved_by, st.meta.solved_by)
        self.assertEqual(st2.meta.starting_model, st.meta.starting_model)

    def test_read_1pfe_cif(self):
        st = gemmi.read_structure(full_path('1pfe.cif.gz'))
        self.check_1pfe(st)
        mmcif_doc = st.make_mmcif_document()

        # the one-letter sequences are written as in the PDB entry:
        # '(DG)(DC)(DG)(DT)(DA)(DC)(DG)(DC)' and '(DSN)A(N2C)(MVA)(DSN)A(NCY)(MVA)'
        tag = '_entity_poly.pdbx_seq_one_letter_code'
        in_block = gemmi.cif.read(full_path('1pfe.cif.gz')).sole_block()
        def seqs(block):
            return [gemmi.cif.as_string(v) for v in block.find_values(tag)]
        self.assertEqual(seqs(mmcif_doc.sole_block()), seqs(in_block))

        # write structure to cif file and read it back
        out_name = get_path_for_tempfile(suffix='.cif')
        mmcif_doc.write_file(out_name)
        st2 = gemmi.read_structure(out_name)
        os.remove(out_name)
        self.check_1pfe(st2)

        # write structure to mmJSON string and read it back
        json_str = mmcif_doc.as_json(mmjson=True)
        doc = gemmi.cif.read_mmjson_string(json_str)
        st3 = gemmi.make_structure_from_block(doc[0])
        self.check_1pfe(st3)

    def test_read_1pfe_json(self):
        st = gemmi.read_structure(full_path('1pfe.json'))
        self.check_1pfe(st)

    def test_written_symmetry_codes(self):
        # By default, symmetry operations are numbered as in the PDB (mostly
        # as in ITA), which often differs from gemmi's order.
        # 1pfe is P 63 2 2; its links use e.g. 9_555 (-x,-x+y,-z).
        block = gemmi.cif.read(full_path('1pfe.cif.gz'))[0]
        conn_in = block.get_mmcif_category('_struct_conn.')
        st = gemmi.make_structure_from_block(block)
        out = st.make_mmcif_document()[0]
        conn_out = out.get_mmcif_category('_struct_conn.')
        self.assertIn('9_555', conn_in['ptnr2_symmetry'])
        self.assertEqual(dict(zip(conn_out['id'], conn_out['ptnr2_symmetry'])),
                         dict(zip(conn_in['id'], conn_in['ptnr2_symmetry'])))
        # gemmi's own numbering, if requested
        groups = gemmi.MmcifOutputGroups(True,
                                         symop_numbering=gemmi.SymopNumbering.Gemmi)
        out = st.make_mmcif_document(groups)[0]
        self.assertIn('8_555', out.find_values('_struct_conn.ptnr2_symmetry'))
        # P 21 21 21: operation 4 is x+1/2,-y+1/2,-z (it is 3rd in gemmi)
        st = p212121_with_link()
        link, = [line for line in st.make_pdb_headers().splitlines()
                 if line.startswith('LINK')]
        self.assertEqual(link[59:72], '  1555   4555')
        doc = st.make_mmcif_document()
        self.assertEqual(doc[0].find_value('_struct_conn.ptnr2_symmetry'), '4_555')
        opt = gemmi.PdbWriteOptions(symop_numbering=gemmi.SymopNumbering.Gemmi)
        link, = [line for line in st.make_pdb_string(opt).splitlines()
                 if line.startswith('LINK')]
        self.assertEqual(link[59:72], '  1555   3555')

    def test_written_remark_290(self):
        # REMARK 290 lists the operations in the numbering of the symmetry codes
        def remark290_ops(text):
            return [line[24:].strip() for line in text.splitlines()
                    if line.startswith('REMARK 290') and line[18:24] == '555   ']
        st = p212121_with_link()
        opt = gemmi.PdbWriteOptions(symop_numbering=gemmi.SymopNumbering.Gemmi)
        self.assertEqual(remark290_ops(st.make_pdb_string())[3],
                         'X+1/2,-Y+1/2,-Z')
        self.assertEqual(remark290_ops(st.make_pdb_string(opt))[2],
                         'X+1/2,-Y+1/2,-Z')
        # REMARK 290 from the input is replaced (in place)
        path = full_path('1orc.pdb')
        with open(path) as f:
            remark290_in = [line.rstrip('\n') for line in f
                            if line.startswith('REMARK 290')]
        st = gemmi.read_structure(path)
        lines = st.make_pdb_string().splitlines()
        self.assertEqual([line for line in lines
                          if line.startswith('REMARK 290')], remark290_in)
        lines = st.make_pdb_string(opt).splitlines()
        self.assertEqual(remark290_ops('\n'.join(lines)),
                         ['X,Y,Z', '-X+1/2,-Y,Z+1/2',
                          'X+1/2,-Y+1/2,-Z', '-X,Y+1/2,-Z+1/2'])
        numbers = [int(line[7:10]) for line in lines
                   if line.startswith('REMARK') and line[7:10].strip()]
        self.assertEqual(numbers, sorted(numbers))
        # not written for a structure without a unit cell
        st.cell = gemmi.UnitCell()
        st.raw_remarks = []
        self.assertNotIn('REMARK 290', st.make_pdb_string())

    def test_written_symop_list(self):
        # The mmCIF writer lists the operations that symmetry codes refer to.
        block = gemmi.cif.read(full_path('1pfe.cif.gz'))[0]
        st = gemmi.make_structure_from_block(block)
        out = st.make_mmcif_document()[0]
        # 1pfe (P 63 2 2) uses 9_555 for -x,-x+y,-z
        self.assertIn('9_555', out.find_values('_struct_conn.ptnr2_symmetry'))
        symops = out.get_mmcif_category('_symmetry_equiv.')
        self.assertEqual(len(symops['id']), 12)
        self.assertEqual(symops['pos_as_xyz'][8], '-x,-x+y,-z')
        # the same numbering as in the symmetry codes
        groups = gemmi.MmcifOutputGroups(True,
                                         symop_numbering=gemmi.SymopNumbering.Gemmi)
        out = st.make_mmcif_document(groups)[0]
        self.assertEqual(out.find_values('_symmetry_equiv.pos_as_xyz')[7],
                         '-x,-x+y,-z')
        # without _struct_conn, a list is not added to the input block...
        no_conn = gemmi.MmcifOutputGroups(True, conn=False)
        st.update_mmcif_block(block, no_conn)
        self.assertFalse(block.find_mmcif_category('_symmetry_equiv.'))
        # ... and a list from the input (that the input codes refer to) is kept
        block.init_mmcif_loop('_space_group_symop.', ['id', 'operation_xyz'])
        block.find_mmcif_category('_space_group_symop.').append_row(['1', 'x,y,z'])
        st.update_mmcif_block(block, no_conn)
        self.assertEqual(block.find_values('_space_group_symop.id').str(0), '1')
        # with _struct_conn, the list is replaced
        st.update_mmcif_block(block)
        self.assertFalse(block.find_mmcif_category('_space_group_symop.'))
        self.assertEqual(len(block.find_values('_symmetry_equiv.id')), 12)
        # not written for a structure without a unit cell
        st.cell = gemmi.UnitCell()
        self.assertFalse(st.make_mmcif_document()[0]
                         .find_mmcif_category('_symmetry_equiv.'))

    def test_read_1orc(self):
        st = gemmi.read_structure(full_path('1orc.pdb'))
        self.assertEqual(st.resolution, 1.54)
        self.assertAlmostEqual(st.cell.a, 34.77)
        self.assertEqual(st.cell.alpha, 90)
        self.assertEqual(len(st.ncs), 0)
        self.assertEqual(st.meta.authors,
                         ['ALBRIGHT, R.A.', 'MOSSING, M.C.', 'MATTHEWS, B.W.'])
        model = st[0]
        self.assertEqual(len(model), 1)
        self.assertEqual(len(model.subchains()), 2)
        A = model['A']
        waters = A.get_waters()
        self.assertEqual(len(waters), 57)  # FORMUL   2  HOH   *57(H2 O)
        self.assertTrue(all(res.name == 'HOH' for res in waters))
        self.assertTrue(A['3'])
        self.assertFalse(A['0'])
        self.assertEqual([res.seqid.num for res in A if res.seqid.icode != ' '],
                         [56] * 5)
        self.assertEqual(len(A['55']), 1)
        self.assertEqual(len(A['55B']), 0)
        self.assertEqual(len(A['56B']), 1)
        self.assertEqual(A['56'][0].seqid.icode, ' ')
        self.assertEqual(A['56c'][0].seqid.icode, 'C')

        result = gemmi.align_sequence_to_polymer(st.entities[0].full_sequence,
                                                 A.get_polymer(),
                                                 gemmi.PolymerType.Unknown)
        self.assertEqual(result.cigar_str(), '2I64M5I')

    def test_residue_ss_from_file(self):
        st = gemmi.read_structure(full_path('1orc.pdb'))
        A = st[0]['A']

        self.assertEqual(A['7'][0].ss_from_file, gemmi.ResidueSs.Helix)
        self.assertEqual(A['7'][0].strand_sense_from_file,
                         gemmi.ResidueStrandSense.NotStrand)
        self.assertEqual(A['15'][0].ss_from_file, gemmi.ResidueSs.Coil)
        self.assertEqual(A['15'][0].strand_sense_from_file,
                         gemmi.ResidueStrandSense.NotStrand)
        self.assertEqual(A['39'][0].ss_from_file, gemmi.ResidueSs.Strand)
        self.assertEqual(A['39'][0].strand_sense_from_file,
                         gemmi.ResidueStrandSense.First)
        self.assertEqual(A['50'][0].ss_from_file, gemmi.ResidueSs.Strand)
        self.assertEqual(A['50'][0].strand_sense_from_file,
                         gemmi.ResidueStrandSense.Antiparallel)
        self.assertEqual(A['56C'][0].ss_from_file, gemmi.ResidueSs.Strand)
        self.assertEqual(A['56C'][0].strand_sense_from_file,
                         gemmi.ResidueStrandSense.Antiparallel)

    def write_and_read(self, st, via_cif):
        if via_cif:
            st.setup_entities()
            st.assign_label_seq_id()
            doc = st.make_mmcif_document()
            st = gemmi.make_structure_from_block(doc[0])
        out_name = get_path_for_tempfile()
        st.write_pdb(out_name)
        lines = read_lines_and_remove(out_name)
        if via_cif:
            lines = [line for line in lines if not is_remark_from_meta(line)]
        return lines

    def test_read_write_1orc(self, via_cif=False):
        path = full_path('1orc.pdb')
        with open(path) as f:
            expected = [line for line in f if is_written_to_pdb(line, via_cif)]
        st = gemmi.read_structure(path)
        out_lines = self.write_and_read(st, via_cif)
        self.assertEqual(expected, out_lines)

    def test_read_write_1orc_via_cif(self):
        self.test_read_write_1orc(via_cif=True)

    def test_read_write_1lzh(self, via_cif=False):
        path = full_path('1lzh.pdb.gz')
        with gzip.open(path, mode='rt') as f:
            expected = [line for line in f if is_written_to_pdb(line, via_cif)]
        out_lines = self.write_and_read(gemmi.read_structure(path), via_cif)
        self.assertEqual(expected[0], out_lines[0])
        # TITLE lines differ because the text is broken at different word
        self.assertEqual(expected[3:], out_lines[3:])

    def test_read_write_1lzh_via_cif(self):
        self.test_read_write_1lzh(via_cif=True)

    def test_ncs_in_1lzh(self):
        st = gemmi.read_structure(full_path('1lzh.pdb.gz'))
        self.assertEqual(len(st.ncs), 1)
        A, B = st[0]
        for ra, rb in zip(A, B):
            pa = ra['CA'][0].pos
            pb = rb['CA'][0].pos
            image_of_pb = st.ncs[0].apply(pb)
            self.assertTrue(pa.dist(image_of_pb) < 0.01)

    def test_read_write_5cvz_final(self, via_cif=False):
        path = full_path('5cvz_final.pdb')
        with open(path) as f:
            expected = [line.rstrip() for line in f
                        if is_written_to_pdb(line, via_cif)
                        # SCALE is not written b/c CRYST1 has more precision.
                        and line[:5] != 'SCALE']
        st = gemmi.read_structure(path)
        if via_cif:
            # input file w/o TER record -> subchains not setup automatically
            st.setup_entities()
            doc = st.make_mmcif_document()
            st = gemmi.make_structure_from_block(doc[0])
        out_lines = self.write_and_read(st, via_cif=False)
        # the input file has no REMARK 290, but it gets generated
        out_lines = [line for line in out_lines if line[:10] != 'REMARK 290']
        if via_cif:
            out_lines = [line for line in out_lines
                         # input file has no REMARK 2, but it gets generated
                         # from REMARK 3 when going pdb->cif->pdb
                         if line[:10] != 'REMARK   2'
                         and not is_remark_from_meta(line)
                         and line[:5] != 'TER  ']
        self.assertEqual(expected, [line.rstrip() for line in out_lines])

    def test_read_write_5cvz_final_via_cif(self):
        self.test_read_write_5cvz_final(via_cif=True)

    def test_read_write_4oz7(self, via_cif=False):
        path = full_path('4oz7.pdb')
        with open(path) as f:
            expected = [line for line in f
                        if is_written_to_pdb(line, via_cif)
                        or line.startswith('SITE')]
        st = gemmi.read_structure(path, merge_chain_parts=False)
        out_lines = self.write_and_read(st, via_cif)
        if via_cif:
            out_lines = [line for line in out_lines
                         if not line.startswith('REMARK 800')]
        self.assertEqual(expected, out_lines)

    def test_read_write_4oz7_via_cif(self):
        self.test_read_write_4oz7(via_cif=True)

    def test_site_roundtrip_4oz7_via_cif(self):
        path = full_path('4oz7.pdb')
        with open(path) as f:
            expected = [line.rstrip() for line in f if line.startswith('SITE')]
        st = gemmi.read_structure(path, merge_chain_parts=False)
        self.assertEqual(len(st.sites), 5)
        out_lines = [
            line.rstrip() for line in self.write_and_read(
                st, via_cif=True) if line.startswith('SITE')]
        self.assertEqual(expected, out_lines)

    @unittest.skipIf(PDB is None, "BioPython not installed.")
    def test_reading_output_mmcif_with_biopython(self):
        path = full_path('4oz7.pdb')
        st = gemmi.read_structure(path)
        groups = gemmi.MmcifOutputGroups(True)
        # BioPython parser chokes without _atom_site.group_PDB
        # groups.group_pdb = False
        doc = st.make_mmcif_document(groups)
        parser = PDB.MMCIFParser(QUIET=True)
        parser.get_structure("none", StringIO(doc.as_string()))

    def test_pdb_element_names(self):
        pdb_line = "HETATM 4154 MG    MG A 341       1.384  19.340  11.968" \
                   "  1.00 67.64          MG"
        for line in [pdb_line, pdb_line.strip(' MG'), pdb_line[:-2] + '  ']:
            st = gemmi.read_pdb_string(line)
            residue = st[0].sole_residue('A', gemmi.SeqId(341, ' '))
            mg_atom = residue.sole_atom('MG')
            self.assertEqual(mg_atom.element.name, 'Mg')
            self.assertEqual(mg_atom.padded_name(), 'MG')
            self.assertAlmostEqual(mg_atom.b_iso, 67.64, delta=1e-6)
        mg_atom.element = gemmi.Element('Cu')
        self.assertEqual(mg_atom.element.name, 'Cu')

    def test_pdb_misaligned_element(self):
        pdb_line = "ATOM      7 S    SUB A   7      34.489 -14.293  34.343" \
                   "  0.29 43.77          S"
        for line in [pdb_line, pdb_line + '\n', pdb_line + '\r\n']:
            st = gemmi.read_pdb_string(line)
            atom = st[0].sole_residue('A', gemmi.SeqId('7')).sole_atom('S')
            self.assertEqual(atom.element.name, 'S')

    def test_pdb_element_names_from_amber(self):
        st = gemmi.read_pdb_string(AMBER_FRAGMENT)
        residue = st[0][''][0]
        self.assertEqual(residue.sole_atom('CB').element, gemmi.Element('C'))
        self.assertEqual(residue.sole_atom('HB').element, gemmi.Element('H'))
        self.assertEqual(residue.sole_atom('CG1').element, gemmi.Element('C'))
        self.assertEqual(residue.sole_atom('HG11').element, gemmi.Element('H'))
        lines = AMBER_FRAGMENT.splitlines()
        for n, atom in enumerate(residue):
            self.assertEqual(atom.padded_name(), lines[n][12:16].rstrip())
        chain = gemmi.read_pdb_string(FRAGMENT_WITH_HG)[0]['P']
        self.assertEqual(chain[0].sole_atom('HG').element, gemmi.Element('Hg'))
        self.assertEqual(chain[1].sole_atom('HG1').element, gemmi.Element('Hg'))

    def test_pdb_element_names_from_trjconv(self):
        st = gemmi.read_pdb_string(TRJCONV_FRAGMENT)
        residue = st[0][''][0]
        expected = ['C', 'H', 'H', 'O', 'P', 'O', 'O', 'O']
        lines = TRJCONV_FRAGMENT.splitlines()
        for n, atom in enumerate(residue):
            self.assertEqual(atom.element.name, expected[n])
            self.assertEqual(atom.padded_name(), lines[n][12:16].rstrip())

    def test_4hhh_frag(self):
        path = full_path('4hhh_frag.pdb')
        with open(path) as f:
            frag = f.read()
        st = gemmi.read_pdb_string(frag)
        in_headers = frag.splitlines()
        out_headers = [line for line in st.make_pdb_headers().splitlines()
                       if not line.startswith('REMARK 290')]
        self.assertEqual(in_headers[0], out_headers[0])
        # the difference 4555 vs 2555 doesn't matter for us
        self.assertEqual(in_headers[1], out_headers[1].replace(' 4555 ',
                                                               ' 2555 '))
        self.assertEqual(in_headers[2], out_headers[2])

    def test_blank_mmcif(self):
        input_block = gemmi.cif.Block('empty')
        st = gemmi.make_structure_from_block(input_block)
        self.assertEqual(st.name, 'empty')
        output_block = st.make_mmcif_document().sole_block()
        self.assertEqual(output_block.get_mmcif_category_names(), [])

    def test_blank_chain(self):
        st = gemmi.read_pdb_string(BLANK_CHAIN_FRAGMENT)
        out_name = get_path_for_tempfile()
        st.write_minimal_pdb(out_name)
        out = read_lines_and_remove(out_name)
        # CRYST1 differs (50.000 not 50.00 and added P1).
        # ATOM lines have added element names.
        trimmed_out = [line[:66] for line in out[1:]]
        self.assertEqual(trimmed_out, BLANK_CHAIN_FRAGMENT.splitlines()[1:])

    def test_ncs(self):
        st = gemmi.read_structure(full_path('5cvz_final.pdb'))
        self.assertEqual(len(st.cell.images), 20 * 12 - 1)
        self.assertEqual(st.resolution, 3.29)
        first_atom = st[0].sole_residue('A', gemmi.SeqId(17, ' '))[0]
        ne2 = st[0].sole_residue('A', gemmi.SeqId('63')).sole_atom('NE2')
        direct_dist = first_atom.pos.dist(ne2.pos)
        self.assertAlmostEqual(direct_dist, 34.89, delta=1e-2)
        nearest_image = st.cell.find_nearest_image(first_atom.pos, ne2.pos)
        nearest_dist = nearest_image.dist()
        self.assertAlmostEqual(nearest_dist, 8.02, delta=1e-2)

        # test __getitem__(splice) - unrelated to NCS (sometimes we put
        # unrelated tests together to avoid reading the same file again)
        chain = st[0]['A']
        res = chain.next_residue(chain[:5][0])
        self.assertTrue(res is chain[1])

    def test_ssbond(self):
        st = gemmi.read_pdb_string(SSBOND_FRAGMENT)
        out = st.make_pdb_headers().splitlines()
        self.assertEqual(out[1], 'REMARK 290'.ljust(80))
        out = [line for line in out if not line.startswith('REMARK 290')]
        self.assertEqual(out, SSBOND_FRAGMENT.splitlines()[:3])

    def test_ssbond_again(self):
        st = gemmi.read_pdb_string(SSBOND_FRAGMENT)
        doc = st.make_mmcif_document()
        st2 = gemmi.make_structure_from_block(doc[0])
        out = [line for line in st2.make_pdb_headers().splitlines()
               if not line.startswith('REMARK 290')]
        self.assertEqual(out, SSBOND_FRAGMENT.splitlines()[:3])

    def test_short_ssbond(self):
        st = gemmi.read_pdb_string(SHORT_SSBOND)
        out = st.make_pdb_headers()
        self.assertEqual(out.splitlines()[0],
                         SHORT_SSBOND.splitlines()[0]
                         + "                          1555   1555  2.06  ")

    def test_link_to_altloc_atoms(self):
        # LINK has no altlocs, NE2 is present only as A and B
        st = gemmi.read_pdb_string(LINK_TO_ALTLOCS)
        self.assertEqual(st.connections[0].partner2.altloc, '\0')
        out = [line.rstrip() for line in st.make_pdb_headers().splitlines()]
        self.assertIn(LINK_TO_ALTLOCS.splitlines()[0], out)
        doc = st.make_mmcif_document()
        tags = ['ptnr1_label_atom_id', 'pdbx_ptnr1_label_alt_id',
                'ptnr2_label_atom_id', 'pdbx_ptnr2_label_alt_id',
                'ptnr2_symmetry', 'pdbx_dist_value']
        row = doc[0].find('_struct_conn.', tags)[0]
        # names written, no altloc added, distance from the closest conformer
        self.assertEqual(list(row), ['ZN', '?', 'NE2', '?', '1_555', '2.1000'])

    def test_ssbond_to_altloc_atoms(self):
        st = gemmi.read_pdb_string(SSBOND_TO_ALTLOCS)
        # as read from mmCIF with pdbx_ptnr1_label_alt_id '?'
        st.connections[0].partner1.altloc = '\0'
        out = st.make_pdb_headers().splitlines()
        ssbonds = [line for line in out if line.startswith('SSBOND')]
        self.assertEqual(len(ssbonds), 1)
        self.assertEqual(ssbonds[0].rstrip(),
                         SSBOND_TO_ALTLOCS.splitlines()[0])
        doc = st.make_mmcif_document()
        row = doc[0].find('_struct_conn.', ['ptnr1_label_atom_id',
                                            'pdbx_ptnr1_label_alt_id',
                                            'pdbx_dist_value'])[0]
        self.assertEqual(list(row), ['SG', '?', '2.0400'])

    def test_add_remove(self):
        st = gemmi.read_pdb_string(SSBOND_FRAGMENT)
        st.add_model(st[0])
        st.renumber_models()
        res = st[0].sole_residue('A', gemmi.SeqId('310'))
        self.assertEqual(len(res), 1)
        res.remove_atom('SG', ' ')
        self.assertEqual(len(res), 0)
        res = st[1].sole_residue('A', gemmi.SeqId('310'))
        self.assertEqual(len(res), 1)
        self.assertEqual(len(st[0]['A']), 7)
        del st[0]['A'][3]
        self.assertEqual(len(st[0]['A']), 6)
        self.assertEqual(len(st), 2)
        self.assertEqual(st[0].num, 1)
        del st[0]
        self.assertEqual(len(st), 1)
        self.assertEqual(st[0].num, 2)
        st.renumber_models()
        self.assertEqual(st[0].num, 1)
        st.add_model(st[0])
        st.add_model(st[0])
        st.renumber_models()
        self.assertEqual(st[0].num, 1)
        self.assertEqual(st[-1].num, 3)
        del st[:-1]
        self.assertEqual(len(st), 1)
        self.assertEqual(st[0].num, 3)
        del st[0]
        self.assertEqual(len(st), 0)

    def test_remove2(self):
        # test also save_doc
        saved_doc = gemmi.cif.Document()
        st = gemmi.read_structure(full_path('1pfe.cif.gz'), save_doc=saved_doc)
        self.assertEqual(saved_doc[0].name, '1PFE')
        self.assertEqual(saved_doc[0].find_value('_entity_name_com.name'),
                         "'QUINOMYCIN A'")
        model = st[0]
        self.assertEqual(len(model), 2)
        b = model['B']
        self.assertEqual(b[0].name, 'DSN')
        del b['1']['DSN']
        self.assertEqual(b[0].name, 'ALA')
        del b[0]
        self.assertEqual(b[0].name, 'N2C')

        # test append_residues()
        self.assertEqual(len(b), 20)
        b.append_residues(b[:5], min_sep=10)
        self.assertEqual(len(b), 25)

        # test append_residues() with empty chain
        new_chain = gemmi.Chain('X')
        new_chain.append_residues(b[:5], min_sep=1)
        self.assertEqual(len(new_chain), 5)

        # test adding and removing chains
        model.add_chain(new_chain, unique_name=False)
        model.add_chain(new_chain, unique_name=True)
        model.add_chain(new_chain)
        self.assertEqual([chain.name for chain in model], list('ABXCX'))
        del model[2:]
        model.add_chain(new_chain, unique_name=True)
        self.assertEqual([chain.name for chain in model], list('ABX'))
        del model[-1]
        del model['A']
        self.assertEqual(len(model), 1)
        self.assertEqual(model[0].name, 'B')
        doc = st.make_mmcif_document()
        ref_seq = doc[0].get_mmcif_category('_struct_ref_seq')
        self.assertEqual(ref_seq['pdbx_strand_id'], ['B'])

    def test_seqadv_to_mmcif(self):
        # Header only. The second row ends before the optional database fields.
        rows = ('SEQADV Z9ZZ X01 Q   -3K TEST TEST00001 X02     0 Archive note',
                'SEQADV Z9ZZ X03 Q    0  TEST TEST00001')
        st = gemmi.read_pdb_string('\n'.join(rows) + '\n')
        block = gemmi.cif.read_string(st.make_mmcif_document().as_string())[0]
        cat = block.get_mmcif_category('_struct_ref_seq_dif.')
        self.assertEqual(cat, {
            'align_id': [None, None], 'pdbx_pdb_id_code': ['Z9ZZ'] * 2,
            'mon_id': ['X01', 'X03'], 'pdbx_pdb_strand_id': ['Q'] * 2,
            'pdbx_auth_seq_num': ['-3', '0'], 'pdbx_pdb_ins_code': ['K', None],
            'pdbx_seq_db_name': ['TEST'] * 2,
            'pdbx_seq_db_accession_code': ['TEST00001'] * 2,
            'db_mon_id': ['X02', False], 'pdbx_seq_db_seq_num': ['0', False],
            'details': ['Archive note', None], 'seq_num': [None, None],
            'pdbx_ordinal': ['1', '2']})
        again = gemmi.make_structure_from_block(block)
        self.assertEqual([s for s in again.make_pdb_string().splitlines()
                          if s.startswith('SEQADV')],
                         ['SEQADV Z9ZZ X01 Q   -3K TEST TEST00001 X02     0 ARCHIVE NOTE'.ljust(80),
                          rows[1].ljust(80)])

    def test_struct_ref_seq_dif_to_pdb(self):
        # Deliberately distinct author, label and database positions.
        text = '''data_Z9ZZ
_struct_ref_seq_dif.align_id link7
_struct_ref_seq_dif.pdbx_pdb_id_code Z9ZZ
_struct_ref_seq_dif.mon_id X04
_struct_ref_seq_dif.pdbx_pdb_strand_id R
_struct_ref_seq_dif.seq_num 11
_struct_ref_seq_dif.pdbx_auth_seq_num 42
_struct_ref_seq_dif.pdbx_pdb_ins_code J
_struct_ref_seq_dif.pdbx_seq_db_name TEST
_struct_ref_seq_dif.pdbx_seq_db_accession_code T00000002
_struct_ref_seq_dif.db_mon_id X05
_struct_ref_seq_dif.pdbx_seq_db_seq_num -10
_struct_ref_seq_dif.details 'Second note'
_struct_ref_seq_dif.pdbx_ordinal 8
'''
        block = gemmi.cif.read_string(text)[0]
        st = pickle.loads(pickle.dumps(gemmi.make_structure_from_block(block)))
        rows = [s for s in st.make_pdb_string().splitlines() if s.startswith('SEQADV')]
        expected = 'SEQADV Z9ZZ X04 R   42J TEST T00000002 X05   -10 SECOND NOTE'
        self.assertEqual(rows, [expected.ljust(80)])
        cat = '_struct_ref_seq_dif.'
        self.assertEqual(st.make_mmcif_block().get_mmcif_category(cat),
                         block.get_mmcif_category(cat))

    def test_seqadv_alignment_key(self):
        # One placeholder atom locates the strand for the DBREF writer.
        pdb = '''\
DBREF  Z9ZZ Q   -3K   -3K TEST   T0000002 ENTRY            0      0
SEQADV Z9ZZ X01 Q   -3K TEST T0000002  X02     0 Archive note
SEQRES   1 Q    1  X01
ATOM      1  C   X01 Q  -3K      0.000   0.000   0.000  1.00 10.00           C
TER
'''
        st = gemmi.read_pdb_string(pdb)
        block = st.make_mmcif_block()
        parent = '_struct_ref_seq.align_id'
        child = '_struct_ref_seq_dif.align_id'
        self.assertEqual(list(block.find_values(parent)), ['1'])
        self.assertEqual(list(block.find_values(child)), ['1'])
        # mmCIF alignment IDs are codes, not necessarily consecutive integers.
        for tag in (parent, child):
            block.find_values(tag)[0] = 'link7'
        for header_only in (False, True):
            if header_only:
                block.find_mmcif_category('_atom_site.').erase()
            out = gemmi.make_structure_from_block(block).make_mmcif_block()
            self.assertEqual(list(out.find_values(parent)), ['link7'])
            self.assertEqual(list(out.find_values(child)), ['link7'])

    def test_seqadv_deduplicated_entities_alignment_ids(self):
        # CV-GPhL's case: two identical polymer entities (chains A, B) with
        # their own _struct_ref_seq and _struct_ref_seq_dif rows. When
        # setup_entities() merges them, the second strand's alignment must
        # survive and every SEQADV align_id must still be in _struct_ref_seq.
        source = '''
data_seqadv_dedup
_entry.id TEST
loop_
_entity.id
_entity.type
1 polymer
2 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
1 'polypeptide(L)'
2 'polypeptide(L)'
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
2 1 GLY
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
loop_
_struct_ref.id
_struct_ref.entity_id
_struct_ref.db_name
_struct_ref.db_code
_struct_ref.pdbx_db_accession
_struct_ref.pdbx_db_isoform
1 1 TEST UNIPROT UNIP00001 .
2 2 TEST UNIPROT UNIP00001 .
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_PDB_id_code
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.pdbx_seq_align_beg_ins_code
_struct_ref_seq.seq_align_end
_struct_ref_seq.pdbx_seq_align_end_ins_code
_struct_ref_seq.pdbx_db_accession
_struct_ref_seq.db_align_beg
_struct_ref_seq.pdbx_db_align_beg_ins_code
_struct_ref_seq.db_align_end
_struct_ref_seq.pdbx_db_align_end_ins_code
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
1 1 TEST A 1 ? 1 ? UNIP00001 1 ? 1 ? 1 1
2 2 TEST B 1 ? 1 ? UNIP00001 1 ? 1 ? 1 1
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.pdbx_pdb_id_code
_struct_ref_seq_dif.mon_id
_struct_ref_seq_dif.pdbx_pdb_strand_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.pdbx_pdb_ins_code
_struct_ref_seq_dif.pdbx_seq_db_name
_struct_ref_seq_dif.pdbx_seq_db_accession_code
_struct_ref_seq_dif.db_mon_id
_struct_ref_seq_dif.pdbx_seq_db_seq_num
_struct_ref_seq_dif.details
_struct_ref_seq_dif.pdbx_auth_seq_num
_struct_ref_seq_dif.pdbx_ordinal
1 TEST GLY A 1 ? TEST UNIP00001 GLY 1 'note A' 1 1
2 TEST GLY B 1 ? TEST UNIP00001 GLY 1 'note B' 1 2
'''
        block = gemmi.cif.read_string(source)[0]
        st = gemmi.make_structure_from_block(block)
        self.assertEqual(len(st.entities), 2)
        self.assertEqual(len(st.seqadv), 2)
        self.assertEqual(st.entities[0].subchains, ['A'])
        self.assertEqual(st.entities[1].subchains, ['B'])
        st.setup_entities()
        self.assertEqual(len(st.entities), 1)
        self.assertEqual(st.entities[0].subchains, ['A', 'B'])
        doc = st.make_mmcif_document()
        out = doc[0]
        ref_ids = list(out.find_values('_struct_ref_seq.align_id'))
        ref_strands = list(out.find_values('_struct_ref_seq.pdbx_strand_id'))
        adv_ids = list(out.find_values('_struct_ref_seq_dif.align_id'))
        adv_strands = list(out.find_values('_struct_ref_seq_dif.pdbx_pdb_strand_id'))
        self.assertEqual(ref_ids, ['1', '2'])
        self.assertEqual(ref_strands, ['A', 'B'])
        self.assertEqual(adv_ids, ['1', '2'])
        self.assertEqual(adv_strands, ['A', 'B'])
        # Guard the general invariant: no SEQADV row may have a dangling
        # align_id and its strand must match the alignment's strand.
        for align_id, strand in zip(adv_ids, adv_strands):
            self.assertIn(align_id, ref_ids)
            self.assertEqual(ref_strands[ref_ids.index(align_id)], strand)

    def test_seqadv_field_limits(self):
        # An overlong comment is truncated, not an error (MODRES behaves the
        # same way), and only the comment columns are upper-cased.
        block = gemmi.cif.read_string('''data_test
_struct_ref_seq_dif.align_id ?
_struct_ref_seq_dif.details 'Too long for a PDB comment'
''')[0]
        st = gemmi.make_structure_from_block(block)
        rows = [s for s in st.make_pdb_string().splitlines() if s.startswith('SEQADV')]
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0][49:70], 'TOO LONG FOR A PDB CO')
        opt = gemmi.PdbWriteOptions()
        opt.seqres_records = False
        self.assertNotIn('SEQADV', st.make_pdb_string(opt))
        groups = gemmi.MmcifOutputGroups(True)
        groups.struct_ref = False
        self.assertNotIn('_struct_ref_seq_dif.', st.make_mmcif_document(groups).as_string())
        st.seqadv = []
        st.update_mmcif_block(block)
        self.assertFalse(block.find_mmcif_category('_struct_ref_seq_dif.'))

    def test_seqadv_unrepresentable_row_skipped(self):
        # An identifier wider than its fixed columns would name a different
        # record if truncated, so the row is omitted silently while the rest
        # of the file is still written. Only mmCIF input can produce such a
        # row: the PDB reader itself stops at the fixed column widths.
        block = gemmi.cif.read_string('''data_test
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.pdbx_pdb_id_code
_struct_ref_seq_dif.mon_id
_struct_ref_seq_dif.pdbx_pdb_strand_id
_struct_ref_seq_dif.pdbx_auth_seq_num
_struct_ref_seq_dif.pdbx_seq_db_name
_struct_ref_seq_dif.pdbx_seq_db_accession_code
_struct_ref_seq_dif.details
_struct_ref_seq_dif.pdbx_ordinal
? Z9ZZ X01 q     10 TEST T00000001 'note A' 1
? Z9ZZ X03 QLONG 10 TEST T00000001 'note B' 2
? Z9ZZ X03 Q     10000 TEST T00000001 'note C' 3
? Z9ZZ X03 Q     10 TEST T000000001 'note D' 4
''')[0]
        st = gemmi.make_structure_from_block(block)
        pdb = st.make_pdb_string()
        out = [s for s in pdb.splitlines() if s.startswith('SEQADV')]
        self.assertEqual(len(out), 1)
        self.assertEqual(out[0][:22], 'SEQADV Z9ZZ X01 q   10')
        self.assertEqual(out[0][49:70], 'NOTE A'.ljust(21))
        self.assertNotIn('REMARK   5', pdb)

    def test_seqadv_rename_sync(self):
        # rename_chain/rename_residues keep SEQADV in sync; shorten_ccd_codes()
        # renames through rename_residues(), so SEQADV residue names follow.
        def row(mon, chain, auth, db_mon, db_seq, comment):
            line = [" "] * 80
            def put(pos, text, width):
                for k, ch in enumerate(text[:width]):
                    line[pos + k] = ch
            put(0, "SEQADV", 6)       # record name
            put(7, "Z9ZZ", 4)          # entry id
            put(12, mon, 3)            # residue name
            put(15, chain.ljust(2), 2) # chain
            put(18, auth.rjust(4), 4)  # author sequence number
            put(24, "TEST", 4)         # database
            put(29, "T00000001", 9)    # accession
            put(39, db_mon, 3)         # database residue
            put(43, db_seq.rjust(5), 5)
            put(49, comment, 21)       # comment
            return "".join(line).rstrip()

        rows = (row("X01", "Q", "10", "X02", "0", "note A"),
                row("X02", "R", "11", "X03", "0", "note B"))
        st = gemmi.read_pdb_string("\n".join(rows) + "\n")
        self.assertEqual([a.chain_name for a in st.seqadv], ["Q", "R"])
        self.assertEqual([a.mon_id for a in st.seqadv], ["X01", "X02"])
        st.rename_chain("Q", "W")
        st.rename_residues("X02", "NCY")
        self.assertEqual([a.chain_name for a in st.seqadv], ["W", "R"])
        self.assertEqual([a.mon_id for a in st.seqadv], ["X01", "NCY"])
        out = [s for s in st.make_pdb_string().splitlines()
               if s.startswith("SEQADV")]
        self.assertEqual(len(out), 2)
        # Chain and residue renames reached the written record, and the
        # comment is upper-cased like MODRES. A one-character chain is
        # right-aligned in its two columns, as in tests/1orc.pdb.
        self.assertEqual(out[0][15:17], " W")
        self.assertEqual(out[1][12:15], "NCY")
        self.assertEqual(out[0][49:70], "NOTE A".ljust(21))
        self.assertEqual(out[1][49:70], "NOTE B".ljust(21))

    def test_seqadv_1orc_1pfe_roundtrip(self):
        # The reviewer's round-trip cases: 1orc SEQADV lines (with insertion
        # codes) and 1pfe _struct_ref_seq_dif rows must survive unchanged.
        st = gemmi.read_structure(full_path('1orc.pdb'))
        rows = [s.rstrip() for s in st.make_pdb_string().splitlines()
                if s.startswith('SEQADV')]
        with open(full_path('1orc.pdb')) as f:
            expected = [l.rstrip() for l in f if l.startswith('SEQADV')]
        self.assertEqual(len(rows), 5)
        self.assertEqual(rows, expected)
        st = gemmi.read_structure(full_path('1pfe.cif.gz'))
        doc = st.make_mmcif_document().as_string()
        self.assertIn('2 1PFE N2C B 3 ? NOR NOR01126 NCY 3 MICROHETEROGENEITY 3 1', doc)
        self.assertIn('2 1PFE NCY B 7 ? NOR NOR01126 N2C 7 MICROHETEROGENEITY 7 2', doc)

    def test_no_seqadv(self):
        st = gemmi.read_pdb_string('END\n')
        self.assertNotIn('_struct_ref_seq_dif.', st.make_mmcif_document().as_string())
        block = gemmi.cif.read_string('data_empty\n_entry.id empty')[0]
        self.assertNotIn('SEQADV', gemmi.make_structure_from_block(block).make_pdb_string())

    def test_empty_strand_id_struct_ref_seq(self):
        # A blank chain name (e.g. a PDB file with no chain ID) gives an empty
        # _struct_ref_seq.pdbx_strand_id. It must be written as a quoted empty
        # string (''), not dropped: dropping it leaves the loop row one value
        # short, which makes the whole file unreadable.
        st = gemmi.read_structure(full_path('1pfe.cif.gz'))
        for chain in st[0]:
            if chain.name == 'B':
                chain.name = ''
        doc = st.make_mmcif_document()
        strand_ids = doc[0].find_values('_struct_ref_seq.pdbx_strand_id')
        self.assertEqual([gemmi.cif.as_string(v) for v in strand_ids], ['A', ''])
        # Round-trip: writing then re-reading must not raise on a ragged loop.
        reparsed = gemmi.cif.read_string(doc.as_string())
        self.assertEqual(reparsed[0].find_values('_struct_ref_seq.pdbx_strand_id')
                         .str(1), '')

    def test_first_conformer(self):
        model = gemmi.read_structure(full_path('1pfe.cif.gz'))[0]
        b = model['B']
        self.assertEqual([res.name for res in b if not res.is_water()],
                         ['DSN', 'ALA', 'N2C', 'NCY', 'MVA', 'DSN',
                          'ALA', 'NCY', 'N2C', 'MVA', 'QUI', 'QUI'])
        self.assertEqual([res.name for res in b.first_conformer()
                          if not res.is_water()],
                         ['DSN', 'ALA', 'N2C', 'MVA', 'DSN',
                          'ALA', 'NCY', 'MVA', 'QUI', 'QUI'])
        polymer = b.get_polymer()
        self.assertEqual([res.name for res in polymer],
                         ['DSN', 'ALA', 'N2C', 'NCY', 'MVA', 'DSN',
                          'ALA', 'NCY', 'N2C', 'MVA'])
        self.assertEqual([res.name for res in polymer.first_conformer()],
                         ['DSN', 'ALA', 'N2C', 'MVA', 'DSN',
                          'ALA', 'NCY', 'MVA'])
        self.assertEqual(len(polymer), 10)
        self.assertEqual(polymer.length(), 8)
        # The bond between 4 MVA(v) and 5 DSN(s) is between C and OG
        # (so it's not a peptide bond as expected). Depending on the heuristic
        # used to determine gaps, this sequence could have a gap in the middle.
        self.assertEqual(polymer.make_one_letter_sequence(), 'sAXvsAXv')
        self.assertEqual([res.name for res in b.get_ligands()], ['QUI', 'QUI'])
        res1 = model.sole_residue('A', gemmi.SeqId('1'))
        self.assertEqual([atom.name for atom in res1.first_conformer()],
                         [atom.name for atom in res1 if atom.altloc != 'B'])

    def test_model_all(self):
        model = gemmi.Model(1)
        for name in 'ABCDEFG':
            model.add_chain(gemmi.Chain(name))
        expected = []
        for cname in 'BCF':
            chain = model[cname]
            for _ in range(7):
                chain.add_residue(gemmi.Residue())
            for (r, name) in [(2, '0'), (2, '1'), (3, '2'), (5, '3')]:
                a = gemmi.Atom()
                a.name = cname + name
                expected.append(a.name)
                chain[r].add_atom(a)
        self.assertEqual([cra.atom.name for cra in model.all()], expected)
        st = gemmi.Structure()
        st.add_model(model)
        st.remove_empty_chains()
        self.assertEqual([cra.atom.name for cra in model.all()], expected)

    def test_different_altloc_order(self):
        st = gemmi.read_pdb_string(UNORDERED_ALTLOC_FRAGMENT)
        chain = st[0]['A']
        cb = chain['9']['SER']['CB']
        cb_numbers = [atom.serial for atom in cb]
        self.assertEqual(cb_numbers, [59, 65])
        self.assertEqual(cb[0].serial, 59)
        self.assertEqual(cb[1].serial, 65)
        self.assertEqual(cb[-1].serial, 65)
        self.assertEqual(cb[-2].serial, 59)
        self.assertEqual(chain.count_atom_sites(), 14)
        self.assertEqual(chain.count_occupancies(), 8)
        st.remove_alternative_conformations()
        self.assertEqual(chain.count_atom_sites(), 8)

    def test_extract_sequence_info(self):
        st = gemmi.read_structure(full_path('5cvz_final.pdb'))
        st.add_entity_types()
        polymer = st[0][0].get_polymer()
        self.assertEqual(polymer.check_polymer_type(),
                         gemmi.PolymerType.PeptideL)
        expected = ('AAATSLVYDTCYVTLTERATTSFQRQSFPTLKGMGDRAFQVVAFTIQGVS'
                    'AAPLMYNARLYNPGDTDSVHATGVQLMGTVPRTVRLTPRVGQNNWFFGNT'
                    'EEAETILAIDGLVSTKGANAPSNTVIVTGCFRLAPSELQSS')
        self.assertEqual(polymer.make_one_letter_sequence(), expected)

    def test_assembly(self):
        st = gemmi.read_structure(full_path('1pfe.cif.gz'),
                                  merge_chain_parts=False)
        model = st[0]
        ch_names = [ch.name for ch in model]
        self.assertEqual(['A', 'B', 'A', 'B', 'A', 'B'], ch_names)
        model_mass = model.calculate_mass()

        self.assertEqual(len(st.assemblies), 1)
        asem = st.assemblies[0]
        bio = gemmi.make_assembly(asem, model,
                                  gemmi.HowToNameCopiedChain.Short)
        new_naming = {'A': 'C', 'B': 'D'}
        self.assertEqual([ch.name for ch in bio],
                         ch_names + [new_naming[x] for x in ch_names])
        self.assertAlmostEqual(bio.calculate_mass(), 2 * model_mass)

        bio = gemmi.make_assembly(asem, model,
                                  gemmi.HowToNameCopiedChain.AddNumber)
        self.assertEqual([ch.name for ch in bio],
                         [x+'1' for x in ch_names] + [x+'2' for x in ch_names])

    def test_assembly_naming(self):
        st = gemmi.read_structure(full_path('4oz7.pdb'))
        model = st[0]
        a1 = st.assemblies[1]
        bio = gemmi.make_assembly(a1, model,
                                  gemmi.HowToNameCopiedChain.AddNumber)
        self.assertEqual([ch.name for ch in bio], ['B1'])
        bio = gemmi.make_assembly(a1, model, gemmi.HowToNameCopiedChain.Dup)
        self.assertEqual([ch.name for ch in bio], ['B'])
        bio = gemmi.make_assembly(a1, model, gemmi.HowToNameCopiedChain.Short)
        self.assertEqual([ch.name for ch in bio], ['B'])

    def _ligand_with_same_asu_link(self):
        st = gemmi.Structure()
        st.cell = gemmi.UnitCell(30, 30, 30, 90, 90, 90)
        model = gemmi.Model(1)
        chain = gemmi.Chain('A')
        res = gemmi.Residue()
        res.name = 'LIG'
        res.seqid = gemmi.SeqId('1')
        for name, x in (('C1', 0.0), ('C2', 1.5)):
            atom = gemmi.Atom()
            atom.name = name
            atom.element = gemmi.Element('C')
            atom.pos = gemmi.Position(x, 0, 0)
            res.add_atom(atom)
        chain.add_residue(res)
        model.add_chain(chain)
        st.add_model(model)
        conn = gemmi.Connection()
        conn.name = 'covale1'
        conn.type = gemmi.ConnectionType.Covale
        conn.asu = gemmi.Asu.Same
        conn.partner1 = gemmi.AtomAddress('A', gemmi.SeqId('1'), 'LIG', 'C1')
        conn.partner2 = gemmi.AtomAddress('A', gemmi.SeqId('1'), 'LIG', 'C2')
        st.connections.append(conn)
        return st

    def _connection_rows(self, st):
        return [(conn.name,
                 conn.partner1.chain_name,
                 conn.partner1.res_id.segment,
                 conn.partner2.chain_name)
                for conn in st.connections]

    def test_copied_same_asu_connections_get_distinct_names(self):
        mat = gemmi.Mat33([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        shift = gemmi.Transform(mat, gemmi.Vec3(8, 0, 0))
        how = gemmi.HowToNameCopiedChain.AddNumber

        st = self._ligand_with_same_asu_link()
        assembly = gemmi.Assembly('1')
        gen = gemmi.Assembly.Gen()
        gen.chains = ['A']
        for op_name, vec in (('1', gemmi.Vec3(0, 0, 0)), ('2', gemmi.Vec3(8, 0, 0))):
            op = gemmi.Assembly.Operator()
            op.name = op_name
            op.transform = gemmi.Transform(mat, vec)
            gen.operators.append(op)
        assembly.generators.append(gen)
        st.assemblies.append(assembly)
        st.transform_to_assembly('1', how, merge_dist=0)
        self.assertEqual([ch.name for ch in st[0]], ['A1', 'A2'])
        self.assertEqual(self._connection_rows(st),
                         [('covale1', 'A1', '', 'A1'),
                          ('covale1.1', 'A2', '', 'A2')])
        written = list(st.make_mmcif_document().sole_block()
                       .find_loop('_struct_conn.id'))
        self.assertEqual(written, ['covale1', 'covale1.1'])

        st = self._ligand_with_same_asu_link()
        st.ncs.append(gemmi.NcsOp(shift, '2', False))
        st.expand_ncs(how, 0)
        self.assertEqual([ch.name for ch in st[0]], ['A', 'A1'])
        self.assertEqual(self._connection_rows(st),
                         [('covale1', 'A', '', 'A'),
                          ('covale1.2', 'A1', '', 'A1')])

        st = self._ligand_with_same_asu_link()
        assembly = gemmi.Assembly('1')
        gen = gemmi.Assembly.Gen()
        gen.chains = ['A']
        for op_name in ('1', '2'):
            op = gemmi.Assembly.Operator()
            op.name = op_name
            op.transform = gemmi.Transform(mat, gemmi.Vec3(0, 0, 0))
            gen.operators.append(op)
        assembly.generators.append(gen)
        st.assemblies.append(assembly)
        st.transform_to_assembly('1', gemmi.HowToNameCopiedChain.Dup, merge_dist=0)
        self.assertEqual(self._connection_rows(st),
                         [('covale1', 'A', '', 'A'),
                          ('covale1.1', 'A', '1', 'A')])

    def _ligand_with_links_to_2fold_images(self, n_operators=2):
        # P 1 2 1: C2 is bonded to C2 of its 2-fold image (as in PDB 1b11),
        # and C1 to O3 of the image
        st = gemmi.Structure()
        st.cell = gemmi.UnitCell(20, 20, 20, 90, 90, 90)
        st.spacegroup_hm = 'P 1 2 1'
        st.setup_cell_images()
        model = gemmi.Model(1)
        chain = gemmi.Chain('A')
        res = gemmi.Residue()
        res.name = 'LIG'
        res.seqid = gemmi.SeqId('1')
        for name, el, xyz in (('C1', 'C', (2.0, 5, 0.5)),
                              ('C2', 'C', (0.75, 5, 0)),
                              ('O3', 'O', (-3.5, 5, -0.5))):
            atom = gemmi.Atom()
            atom.name = name
            atom.element = gemmi.Element(el)
            atom.pos = gemmi.Position(*xyz)
            res.add_atom(atom)
        chain.add_residue(res)
        model.add_chain(chain)
        st.add_model(model)
        for conn_name, name1, name2 in (('covale1', 'C2', 'C2'),
                                        ('covale2', 'C1', 'O3')):
            conn = gemmi.Connection()
            conn.name = conn_name
            conn.type = gemmi.ConnectionType.Covale
            conn.asu = gemmi.Asu.Different
            conn.partner1 = gemmi.AtomAddress('A', gemmi.SeqId('1'), 'LIG', name1)
            conn.partner2 = gemmi.AtomAddress('A', gemmi.SeqId('1'), 'LIG', name2)
            st.connections.append(conn)
        assembly = gemmi.Assembly('1')
        gen = gemmi.Assembly.Gen()
        gen.chains = ['A']
        for op_name, diag in (('1', [1, 1, 1]), ('2', [-1, 1, -1]))[:n_operators]:
            op = gemmi.Assembly.Operator()
            op.name = op_name
            mat = gemmi.Mat33([[diag[0], 0, 0], [0, diag[1], 0], [0, 0, diag[2]]])
            op.transform = gemmi.Transform(mat, gemmi.Vec3(0, 0, 0))
            gen.operators.append(op)
        assembly.generators.append(gen)
        st.assemblies.append(assembly)
        return st

    def _connection_distances(self, st):
        model = st[0]
        return [model.find_cra(conn.partner1).atom.pos.dist(
                    model.find_cra(conn.partner2).atom.pos)
                for conn in st.connections]

    def test_assembly_connections_between_copies(self):
        # connections to symmetry images are kept in assemblies (#432)
        st = self._ligand_with_links_to_2fold_images()
        st.transform_to_assembly('1', gemmi.HowToNameCopiedChain.AddNumber)
        self.assertEqual(self._connection_rows(st),
                         [('covale1', 'A1', '', 'A2'),
                          ('covale2', 'A1', '', 'A2'),
                          ('covale2.1', 'A2', '', 'A1')])
        for conn in st.connections:
            self.assertEqual(conn.asu, gemmi.Asu.Same)
        for dist in self._connection_distances(st):
            self.assertAlmostEqual(dist, 1.5, delta=0.02)
        doc = st.make_mmcif_document()
        block = doc.sole_block()
        self.assertEqual(list(block.find_values('_struct_conn.id')),
                         ['covale1', 'covale2', 'covale2.1'])
        self.assertEqual(set(block.find_values('_struct_conn.ptnr2_symmetry')),
                         {'1_555'})
        st2 = gemmi.make_structure_from_block(block)
        self.assertEqual(self._connection_rows(st2), self._connection_rows(st))

        # not with Dup naming: copies differ only in segment, which the
        # writers ignore, so the link would be written with distance 0
        st = self._ligand_with_links_to_2fold_images()
        st.transform_to_assembly('1', gemmi.HowToNameCopiedChain.Dup)
        self.assertEqual(len(st[0]), 2)
        self.assertEqual(len(st.connections), 0)

        # without the copy of the partner the connection is not kept
        st = self._ligand_with_links_to_2fold_images(n_operators=1)
        st.transform_to_assembly('1', gemmi.HowToNameCopiedChain.AddNumber)
        self.assertEqual(len(st.connections), 0)

    def _assembly_with_shifted_copy(self, st):
        assembly = gemmi.Assembly('1')
        gen = gemmi.Assembly.Gen()
        gen.chains = ['A']
        mat = gemmi.Mat33([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
        for op_name, vec in (('1', gemmi.Vec3(0, 0, 0)), ('2', gemmi.Vec3(8, 0, 0))):
            op = gemmi.Assembly.Operator()
            op.name = op_name
            op.transform = gemmi.Transform(mat, vec)
            gen.operators.append(op)
        assembly.generators.append(gen)
        st.assemblies.append(assembly)

    def test_assembly_connections_without_symmetry(self):
        # Connections without symmetry information (Asu.Any) between atoms
        # of the same asu are copied like Asu.Same ones.
        how = gemmi.HowToNameCopiedChain.AddNumber
        expected = [('covale1', 'A1', '', 'A1'), ('covale1.1', 'A2', '', 'A2')]
        # no space group (e.g. a cryo-EM model)
        st = self._ligand_with_same_asu_link()
        st.connections[0].asu = gemmi.Asu.Any
        self._assembly_with_shifted_copy(st)
        st.transform_to_assembly('1', how, merge_dist=0)
        self.assertEqual(self._connection_rows(st), expected)
        self.assertEqual([c.asu for c in st.connections], [gemmi.Asu.Same] * 2)
        # no space group, and the nearest image of C2 is a lattice translation:
        # not a link within the asu, so not copied into the copies
        st = self._ligand_with_same_asu_link()
        st[0][0][0][1].pos = gemmi.Position(28.5, 0, 0)
        st.connections[0].asu = gemmi.Asu.Any
        self._assembly_with_shifted_copy(st)
        st.transform_to_assembly('1', how, merge_dist=0)
        self.assertEqual(len(st.connections), 0)
        # LINK record without the symmetry fields, crystal in P 1
        atom = 'HETATM{:5d} {:4s} LIG A   1    {:8.3f}{:8.3f}{:8.3f}  1.00 20.00           C'
        pdb = '\n'.join([
            'CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1',
            'LINK         C1  LIG A   1                 C2  LIG A   1',
            atom.format(1, ' C1', 0.0, 0, 0),
            atom.format(2, ' C2', 1.5, 0, 0),
            'END', ''])
        st = gemmi.read_pdb_string(pdb)
        self.assertEqual([c.asu for c in st.connections], [gemmi.Asu.Any])
        st.connections[0].name = 'covale1'
        self._assembly_with_shifted_copy(st)
        st.transform_to_assembly('1', how, merge_dist=0)
        self.assertEqual(self._connection_rows(st), expected)
        for conn in st.connections:
            cra1 = st[0].find_cra(conn.partner1)
            cra2 = st[0].find_cra(conn.partner2)
            self.assertAlmostEqual(cra1.atom.pos.dist(cra2.atom.pos), 1.5)
        # links to symmetry images (P 1 2 1, as in the test above) without
        # symmetry information: kept between the copies, as Asu.Different
        st = self._ligand_with_links_to_2fold_images()
        for conn in st.connections:
            conn.asu = gemmi.Asu.Any
        st.transform_to_assembly('1', how)
        self.assertEqual(self._connection_rows(st),
                         [('covale1', 'A1', '', 'A2'),
                          ('covale2', 'A1', '', 'A2'),
                          ('covale2.1', 'A2', '', 'A1')])
        for dist in self._connection_distances(st):
            self.assertAlmostEqual(dist, 1.5, delta=0.02)

    def test_assembly_with_removed_subchain(self):
        # the assembly refers to subchain C (a water) that is not in the model
        block = gemmi.cif.read_string(ASSEMBLY_WITH_WATER_ASYM)[0]
        how = gemmi.HowToNameCopiedChain.Dup
        st = gemmi.make_structure_from_block(block)
        st.transform_to_assembly('1', how)
        self.assertEqual([ch.name for ch in st[0]],
                         ['A', 'B', 'A', 'A', 'B', 'A'])  # the water is chain A
        st = gemmi.make_structure_from_block(block)
        st.remove_waters()
        messages = []
        st.transform_to_assembly('1', how, logging=messages.append)
        self.assertEqual([ch.name for ch in st[0]], ['A', 'B', 'A', 'B'])
        self.assertEqual(sum(len(ch) for ch in st[0]), 2 * (2 + 2))
        self.assertIn('Warning: no subchain C', messages)
        # the same without a logging callback
        st = gemmi.make_structure_from_block(block)
        st.remove_waters()
        st.transform_to_assembly('1', how)
        self.assertEqual([ch.name for ch in st[0]], ['A', 'B', 'A', 'B'])

    def test_assembly_conect(self):
        # CONECT records are copied to each copy in the assembly (#388)
        pdb = """\
REMARK 350 BIOMOLECULE: 1
REMARK 350 APPLY THE FOLLOWING TO CHAINS: A, B
REMARK 350   BIOMT1   1  1.000000  0.000000  0.000000        0.00000
REMARK 350   BIOMT2   1  0.000000  1.000000  0.000000        0.00000
REMARK 350   BIOMT3   1  0.000000  0.000000  1.000000        0.00000
REMARK 350   BIOMT1   2 -1.000000  0.000000  0.000000       20.00000
REMARK 350   BIOMT2   2  0.000000 -1.000000  0.000000       20.00000
REMARK 350   BIOMT3   2  0.000000  0.000000  1.000000        0.00000
CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       5.000   8.000   2.000  1.00 20.00           N
ATOM      2  CA  GLY A   1       6.400   8.000   2.000  1.00 20.00           C
ATOM      3  C   GLY A   1       7.000   9.300   2.000  1.00 20.00           C
ATOM      4  O   GLY A   1       6.300  10.300   2.000  1.00 20.00           O
TER       5      GLY A   1
HETATM    6  C1  LIG B   1       2.000   2.000   2.000  1.00 20.00           C
HETATM    7  C2  LIG B   1       3.500   2.000   2.000  1.00 20.00           C
HETATM    8  O3  LIG B   1       4.200   3.200   2.000  1.00 20.00           O
CONECT    6    7
CONECT    7    6    8
CONECT    8    7
"""
        st = gemmi.read_pdb_string(pdb)
        st.setup_entities()
        st.transform_to_assembly('1', gemmi.HowToNameCopiedChain.AddNumber)
        self.assertEqual(st[0].count_atom_sites(), 14)
        out = st.make_pdb_string(gemmi.PdbWriteOptions(conect_records=True))
        self.assertEqual(sum(line.startswith('CONECT') for line in out.splitlines()), 6)
        # read it back: each CONECT record must connect the ligand atoms
        st2 = gemmi.read_pdb_string(out)
        cras = {cra.atom.serial: cra for cra in st2[0].all()}
        self.assertEqual(len(cras), 14)  # serial numbers are unique
        pairs = [(a, b) for a, partners in st2.conect_map.items() for b in partners]
        self.assertEqual(len(pairs), 8)
        for a, b in pairs:
            self.assertEqual((cras[a].residue.name, cras[b].residue.name), ('LIG', 'LIG'))
            self.assertLess(cras[a].atom.pos.dist(cras[b].atom.pos), 1.6)

    def test_hybrid36(self):
        st = gemmi.read_pdb_string(HY36_EXAMPLE)
        nums = [(cra.atom.serial, cra.residue.seqid.num) for cra in st[0].all()]
        self.assertEqual(nums, [(99998, 9999), (99999, 9999),
                                (100000, 10000), (100001, 10000)])
        minimal_opt = gemmi.PdbWriteOptions(minimal=True)
        out = st.make_pdb_string(minimal_opt).splitlines()
        # original serial numbers are lost when writing pdb, check only seqid
        self.assertEqual(out[1][17:30], 'MET L9999    ')
        self.assertEqual(out[4][17:30], 'VAL LA000    ')

    def test_chem_comp_type_roundtrip(self):
        block = gemmi.cif.read(full_path('5i55.cif'))[0]
        cc_in = block.get_mmcif_category('_chem_comp.')
        expected = dict(zip(cc_in['id'], cc_in['type']))
        self.assertEqual(expected['ALA'], 'L-peptide linking')
        self.assertEqual(expected['HOH'], 'non-polymer')
        st = gemmi.make_structure_from_block(block)
        out = st.make_mmcif_document()[0].get_mmcif_category('_chem_comp.')
        self.assertEqual(dict(zip(out['id'], out['type'])), expected)
        # also when a block is updated (#362)
        st.update_mmcif_block(block)
        cc_out = block.get_mmcif_category('_chem_comp.')
        self.assertEqual(dict(zip(cc_out['id'], cc_out['type'])), expected)
        # the type is not known when the structure was not read from mmCIF
        st_pdb = gemmi.read_structure(full_path('1orc.pdb'))
        cc_pdb = st_pdb.make_mmcif_document()[0].get_mmcif_category('_chem_comp.')
        self.assertEqual(set(cc_pdb['type']), {False})  # '.'

    def test_entity_description_roundtrip(self):
        block = gemmi.cif.read(full_path('5i55.cif'))[0]
        ent_in = block.get_mmcif_category('_entity.')
        self.assertIn('nat', ent_in['src_method'])
        st = gemmi.make_structure_from_block(block)
        self.assertEqual([e.name for e in st.entities], ent_in['id'])
        self.assertEqual([e.src_method for e in st.entities],
                         [x or '' for x in ent_in['src_method']])
        self.assertEqual([e.description for e in st.entities],
                         [x or '' for x in ent_in['pdbx_description']])
        self.assertNotEqual(st.entities[0].description, '')
        ent_out = st.make_mmcif_document()[0].get_mmcif_category('_entity.')
        self.assertEqual(ent_out['id'], ent_in['id'])
        self.assertEqual(ent_out['src_method'], ent_in['src_method'])
        self.assertEqual(ent_out['pdbx_description'], ent_in['pdbx_description'])
        st2 = pickle.loads(pickle.dumps(st))
        self.assertEqual([e.description for e in st2.entities],
                         [e.description for e in st.entities])
        self.assertEqual([e.src_method for e in st2.entities],
                         [e.src_method for e in st.entities])
        # nothing is written if the values are not known
        st_pdb = gemmi.read_structure(full_path('1orc.pdb'))
        ent_pdb = st_pdb.make_mmcif_document()[0].get_mmcif_category('_entity.')
        self.assertEqual(list(ent_pdb), ['id', 'type'])

    def test_ter_writing(self):
        st = gemmi.read_pdb_string(TER_EXAMPLE)
        def write_and_read(**kwargs):
            opt = gemmi.PdbWriteOptions(**kwargs)
            kwargs['minimal'] = True
            st_out = gemmi.read_pdb_string(st.make_pdb_string(opt))
            return [(cra.chain.name + ' ' + cra.atom.name, cra.atom.serial)
                    for cra in st_out[0].all()]
        self.assertEqual(write_and_read(),
                         [('B OXT', 1), ('A CU', 3), ('B CU', 4)])
        st.merge_chain_parts()
        self.assertEqual(write_and_read(),
                         [('B OXT', 1), ('B CU', 3), ('A CU', 4)])
        self.assertEqual(write_and_read(numbered_ter=False),
                         [('B OXT', 1), ('B CU', 2), ('A CU', 3)])
        self.assertEqual(write_and_read(preserve_serial=True),
                         [('B OXT', 1643), ('B CU', 1646), ('A CU', 1645)])
        st.assign_serial_numbers(numbered_ter=True)
        self.assertEqual(write_and_read(preserve_serial=True),
                         [('B OXT', 1), ('B CU', 3), ('A CU', 4)])

    def test_unpickling_corrupted_data(self):
        def unpickle(cls, state):
            obj = cls.__new__(cls)
            obj.__setstate__(state)
            return obj
        def corrupted(obj, attr, value1, value2, byte):
            # find the byte that holds the value and set it to byte
            setattr(obj, attr, value1)
            state1 = obj.__getstate__()
            setattr(obj, attr, value2)
            state2 = obj.__getstate__()
            pos = [i for i in range(len(state1)) if state1[i] != state2[i]]
            self.assertEqual(len(pos), 1)
            state = bytearray(state1)
            state[pos[0]] = byte
            return bytes(state)
        atom = gemmi.Atom()
        # element and calc_flag out of range (both are used as indices)
        state = corrupted(atom, 'element',
                          gemmi.Element('C'), gemmi.Element('N'), 200)
        with self.assertRaises(RuntimeError):
            unpickle(gemmi.Atom, state)
        state = corrupted(atom, 'calc_flag', gemmi.CalcFlag.Determined,
                          gemmi.CalcFlag.Calculated, 100)
        with self.assertRaises(RuntimeError):
            unpickle(gemmi.Atom, state)
        u32 = lambda n: struct.pack('<I', n)
        # Document with source '' and 2^32-1 blocks, but no data for them:
        # rejected before the blocks are allocated
        with self.assertRaises(IndexError):
            unpickle(gemmi.cif.Document, u32(0) + u32(0xffffffff))
        # one block (name '') with one item: invalid item type; truncated item
        doc_with_item = u32(0) + u32(1) + u32(0) + u32(1)
        with self.assertRaises(RuntimeError):
            unpickle(gemmi.cif.Document, doc_with_item + b'\x09' + u32(0))
        with self.assertRaises(IndexError):
            unpickle(gemmi.cif.Document, doc_with_item + b'\x00' + u32(0))
        # save frames nested 100000 times (would overflow the stack)
        level = u32(0) + u32(1) + b'\x02' + u32(0)
        block = level * 100000 + u32(0) + u32(0)
        with self.assertRaises(RuntimeError):
            unpickle(gemmi.cif.Document, u32(0) + u32(1) + block)

    def test_serialization(self):
        st = gemmi.read_structure(full_path('5e5z.pdb'))
        unpickled = pickle.loads(pickle.dumps(st))
        self.assertEqual(st.make_pdb_string(), unpickled.make_pdb_string())
        unpickled[0] = pickle.loads(pickle.dumps(st[0]))
        self.assertEqual(st.make_pdb_string(), unpickled.make_pdb_string())
        chain = st[0][0]
        unpickled_chain = pickle.loads(pickle.dumps(chain))
        self.assertEqual(chain.name, unpickled_chain.name)
        self.assertEqual(len(chain), len(unpickled_chain))
        res = chain[0]
        unpickled_res = pickle.loads(pickle.dumps(res))
        self.assertEqual(res.name, unpickled_res.name)
        self.assertEqual(len(res), len(unpickled_res))
        atom = res[1]
        unpickled_atom = pickle.loads(pickle.dumps(atom))
        self.assertEqual(atom.name, unpickled_atom.name)

    def test_flat(self):
        st = gemmi.read_structure(full_path('5e5z.pdb'))
        fst = gemmi.FlatStructure(st)
        stback = fst.generate_structure()
        self.assertEqual(st.make_pdb_string(), stback.make_pdb_string())
        #self.assertEqual(pickle.dumps(st), pickle.dumps(stback))

    @unittest.skipIf(numpy is None, "requires NumPy")
    def test_flat_arrays(self):
        st = gemmi.read_structure(full_path('5e5z.pdb'))
        fst = gemmi.FlatStructure(st)

        # Test length
        n_atoms = len(fst)
        self.assertEqual(n_atoms, len(fst.b_iso))
        self.assertEqual(n_atoms, len(fst.occ))
        self.assertEqual(n_atoms, len(fst.atom_names))

        # Test shapes
        self.assertEqual(fst.pos.shape, (n_atoms, 3))
        self.assertEqual(fst.atom_names.shape, (n_atoms, 8))
        self.assertEqual(fst.residue_names.shape, (n_atoms, 8))
        self.assertEqual(fst.chain_ids.shape, (n_atoms, 8))
        fst.strings_as_numbers = False
        self.assertEqual(fst.atom_names.shape, (n_atoms,))

        # Test data types
        self.assertEqual(fst.b_iso.dtype, numpy.float32)
        self.assertEqual(fst.occ.dtype, numpy.float32)
        self.assertEqual(fst.pos.dtype, numpy.float64)
        # char arrays can be int8 or uint8 depending on platform
        #self.assertIn(fst.atom_names.dtype, [numpy.int8, numpy.uint8])

        # Test modifying arrays
        if n_atoms > 0:
            # Save original values
            orig_b_iso = fst.b_iso[0].copy()
            orig_occ = fst.occ[0].copy()
            orig_pos = fst.pos[0].copy()

            # Modify values
            fst.b_iso[0] = 99.9
            fst.occ[0] = 0.5
            fst.pos[0] = [1.0, 2.0, 3.0]

            # Verify changes
            self.assertAlmostEqual(fst.b_iso[0], 99.9, places=1)
            self.assertAlmostEqual(fst.occ[0], 0.5, places=1)
            numpy.testing.assert_array_almost_equal(fst.pos[0], [1.0, 2.0, 3.0])

            # Test that changes propagate to generated structure
            st_modified = fst.generate_structure()
            first_atom = next(cra.atom for cra in st_modified[0].all())
            self.assertAlmostEqual(first_atom.b_iso, 99.9, places=1)
            self.assertAlmostEqual(first_atom.occ, 0.5, places=1)
            numpy.testing.assert_array_almost_equal(first_atom.pos.tolist(),
                                                    [1.0, 2.0, 3.0])

            # Restore original values
            fst.b_iso[0] = orig_b_iso
            fst.occ[0] = orig_occ
            fst.pos[0] = orig_pos

    @unittest.skipIf(numpy is None, "requires NumPy")
    def test_flat_bulk_modification(self):
        st = gemmi.read_structure(full_path('5e5z.pdb'))
        fst = gemmi.FlatStructure(st)

        if len(fst) == 0:
            return  # Skip if no atoms

        # Set all B-factors to 20.0
        fst.b_iso[:] = 20.0

        # Verify all B-factors are now 20.0
        numpy.testing.assert_array_equal(fst.b_iso, 20.0)

        # Generate structure and verify B-factors propagated
        st_modified = fst.generate_structure()
        for cra in st_modified[0].all():
            self.assertAlmostEqual(cra.atom.b_iso, 20.0, places=1)

if __name__ == '__main__':
    unittest.main()
