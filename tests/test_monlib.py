#!/usr/bin/env python

import os
import unittest
import gemmi

def full_path(filename):
    return os.path.join(os.path.dirname(__file__), filename)

# A peptide-group monomer with a backbone (N, CA, C, O) and a side chain
# (NZ, CH, C1, O1) that is also described by M-peptide aliases, as the
# side chain of an N-substituted lysine.
ALT_ALIAS_MONLIB_CIF = """
data_comp_list
loop_
_chem_comp.id
_chem_comp.group
NSL peptide

data_comp_NSL
_chem_comp.id NSL
_chem_comp.name 'TEST N-SUBSTITUTED RESIDUE'
_chem_comp.group peptide
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
NSL N N
NSL CA C
NSL C C
NSL O O
NSL NZ N
NSL CH C
NSL C1 C
NSL O1 O
loop_
_chem_comp_alias.comp_id
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
NSL M-peptide NZ N
NSL M-peptide CH CA
NSL M-peptide C1 C
NSL M-peptide O1 O

data_link_list
loop_
_chem_link.id
_chem_link.comp_id_1
_chem_link.mod_id_1
_chem_link.group_comp_1
_chem_link.comp_id_2
_chem_link.mod_id_2
_chem_link.group_comp_2
TRANS . . peptide . . peptide
CIS . . peptide . . peptide
NMTRANS . . peptide . . M-peptide

data_link_TRANS
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
TRANS 1 C 2 N SINGLE 1.337 0.011

data_link_CIS
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
CIS 1 C 2 N SINGLE 1.337 0.011

data_link_NMTRANS
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
NMTRANS 1 C 2 N SINGLE 1.346 0.020
"""

def alt_alias_chain_cif(n_res):
    # Chain of n_res NSL residues; residue i is shifted by 3.8 A along x
    # and mirrored in y for odd i, which makes the peptide planes trans.
    atoms = [('N', 0.0, 0.0, 0.0), ('CA', 1.45, 0.8, 0.0),
             ('C', 2.45, 0.0, 0.0), ('O', 2.7, -1.0, 0.0),
             ('NZ', 1.0, 2.0, 0.0), ('CH', 2.0, 2.5, 0.0),
             ('C1', 3.0, 2.0, 0.0), ('O1', 3.2, 3.0, 0.0)]
    lines = ["data_chain",
             "loop_", "_entity.id", "_entity.type", "1 polymer",
             "loop_", "_entity_poly.entity_id", "_entity_poly.type",
             "1 'polypeptide(L)'",
             "loop_",
             "_atom_site.group_PDB", "_atom_site.id", "_atom_site.type_symbol",
             "_atom_site.label_atom_id", "_atom_site.label_alt_id",
             "_atom_site.label_comp_id", "_atom_site.label_asym_id",
             "_atom_site.label_entity_id", "_atom_site.label_seq_id",
             "_atom_site.pdbx_PDB_ins_code",
             "_atom_site.Cartn_x", "_atom_site.Cartn_y", "_atom_site.Cartn_z",
             "_atom_site.occupancy", "_atom_site.B_iso_or_equiv",
             "_atom_site.auth_seq_id", "_atom_site.auth_asym_id",
             "_atom_site.pdbx_PDB_model_num"]
    serial = 0
    for i in range(n_res):
        for name, x, y, z in atoms:
            serial += 1
            sign = 1 if i % 2 == 0 else -1
            fmt = "ATOM %d %s %s . NSL A 1 %d ? %.3f %.3f %.3f 1 20 %d A 1"
            lines.append(fmt % (serial, name[0], name, i + 1,
                                3.8 * i + x, sign * y, z, i + 1))
    return "\n".join(lines) + "\n"


class TestMonLib(unittest.TestCase):
    def test_path(self):
        path = full_path('')
        monlib = gemmi.read_monomer_lib(path, [])
        self.assertEqual(monlib.path('ALA'), path + "a/ALA.cif")
        self.assertEqual(monlib.path('CON'), path + "c/CON_CON.cif")

    def test_alternative_peptide_alias_links(self):
        # The M-peptide aliases of NSL describe its side chain, so they must
        # not replace the backbone atoms of the peptide link.
        monlib = gemmi.MonLib()
        monlib.read_monomer_doc(gemmi.cif.read_string(ALT_ALIAS_MONLIB_CIF))
        res = gemmi.Residue()
        res.name = 'NSL'
        # match_link() does not check geometry, so TRANS and CIS both match.
        link, invert, al1, al2 = monlib.match_link(res, 'C', '\0',
                                                   res, 'N', '\0')
        self.assertIn(link.id, ('TRANS', 'CIS'))
        self.assertFalse(invert)
        self.assertIsNone(al1)
        self.assertIsNone(al2)
        # NMTRANS is found through the side-chain nitrogen NZ.
        link, invert, al1, al2 = monlib.match_link(res, 'C', '\0',
                                                   res, 'NZ', '\0')
        self.assertEqual(link.id, 'NMTRANS')
        self.assertIsNotNone(al2)
        self.assertEqual(al2.group, gemmi.ChemComp.Group.MPeptide)

    def test_alternative_peptide_alias_topology(self):
        monlib = gemmi.MonLib()
        monlib.read_monomer_doc(gemmi.cif.read_string(ALT_ALIAS_MONLIB_CIF))
        block = gemmi.cif.read_string(alt_alias_chain_cif(3)).sole_block()
        st = gemmi.make_structure_from_block(block)
        topo = gemmi.prepare_topology(st, monlib, model_index=0)
        ri = topo.chain_infos[0].res_infos
        self.assertEqual([link.link_id for link in ri[0].prev], [])
        self.assertEqual([link.link_id for link in ri[1].prev], ['TRANS'])
        self.assertEqual([link.link_id for link in ri[2].prev], ['TRANS'])

    @unittest.skipIf(os.getenv('CLIBD_MON') is None, "$CLIBD_MON not defined.")
    def test_read_monomer_lib(self):
        st = gemmi.read_structure(full_path('4oz7.pdb'))
        resnames = st[0].get_all_residue_names()
        monlib = gemmi.MonLib()
        ok = monlib.read_monomer_lib(os.environ['CLIBD_MON'], resnames)
        self.assertTrue(ok)
        monlib.update_old_atom_names(st)
        topo = gemmi.prepare_topology(st, monlib, model_index=0)
        topo = gemmi.prepare_topology(st, monlib, model_index=0,
                                      h_change=gemmi.HydrogenChange.Shift)
        self.assertIsNotNone(topo)
        # topo = gemmi.prepare_topology(st, monlib, model_index=0,
        #                              h_change=gemmi.HydrogenChange.ReAdd)
        # RuntimeError: Placing of hydrogen bonded to A/22W 6/N failed:
        # Missing angle restraint HN-N-C.


if __name__ == '__main__':
    unittest.main()
