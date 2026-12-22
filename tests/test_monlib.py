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

    def test_linkhunt_mixed_alias_names(self):
        # AAA names its C atom C8 (alias of C), BBB names its N atom N1
        # (alias of N). Each contact pairs an aliased name with a literal one.
        monlib = gemmi.MonLib()
        monlib.read_monomer_doc(gemmi.cif.read_string(MIXED_ALIAS_MONLIB))
        st = gemmi.read_pdb_string(MIXED_ALIAS_PDB)
        res = list(st[0]['A'])
        expected = set()
        for r1, a1, r2, a2 in [(res[0], 'C8', res[1], 'N'),
                               (res[2], 'C', res[3], 'N1')]:
            link = monlib.match_link(r1, a1, '\0', r2, a2, '\0')[0]
            self.assertIsNotNone(link)
            expected.add((frozenset([a1, a2]), link.id))
        self.assertEqual(len(expected), 2)

        lh = gemmi.LinkHunt()
        lh.index_chem_links(monlib)
        found = set()
        for m in lh.find_possible_links(st, 1.2, 0.0):
            self.assertIsNotNone(m.chem_link)
            names = [m.cra1.atom.name, m.cra2.atom.name]
            found.add((frozenset(names), m.chem_link.id))
        self.assertEqual(found, expected)


MIXED_ALIAS_MONLIB = """
data_AAA
_chem_comp.id AAA
_chem_comp.name "test residue A"
_chem_comp.group peptide
_chem_comp.type "L-peptide linking"
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
AAA N N
AAA CA C
AAA C8 C
AAA O O
loop_
_chem_comp_alias.comp_id
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
AAA peptide C8 C

data_BBB
_chem_comp.id BBB
_chem_comp.name "test residue B"
_chem_comp.group peptide
_chem_comp.type "L-peptide linking"
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
BBB N1 N
BBB CA C
BBB C O
BBB O O
loop_
_chem_comp_alias.comp_id
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
BBB peptide N1 N

data_link_TEST
_chem_link.id TEST
_chem_link.group_comp_1 peptide
_chem_link.group_comp_2 peptide
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
TEST 1 C 2 N SINGLE 1.337 0.011
"""

def _pdb_atom(serial, name, resname, resseq, x, y, z):
    return ("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f  1.00  0.00"
            "          %2s" % (serial, name, resname, resseq, x, y, z,
                               name[0]))

# AAA C8 (aliased) to AAA N (literal); BBB C (literal) to BBB N1 (aliased)
MIXED_ALIAS_PDB = "\n".join(
    ["CRYST1   30.000   30.000   30.000  90.00  90.00  90.00 P 1           1",
     _pdb_atom(1, 'C8', 'AAA', 1, 0.0, 0.0, 0.0),
     _pdb_atom(2, 'N', 'AAA', 2, 1.33, 0.0, 0.0),
     _pdb_atom(3, 'C', 'BBB', 3, 5.0, 0.0, 0.0),
     _pdb_atom(4, 'N1', 'BBB', 4, 6.33, 0.0, 0.0),
     "END"]) + "\n"


# Hand-written monomer library: peptide residues AAA, BBB (null C alias),
# NCA (null CA alias) and the TRANS and CIS peptide links.
PEPTIDE_MONLIB = """
data_comp_list
loop_
_chem_comp.id
_chem_comp.group
AAA peptide
BBB peptide
NCA peptide

data_comp_AAA
_chem_comp.id AAA
_chem_comp.type 'L-peptide'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
AAA N N
AAA CA C
AAA C C
AAA O O

data_comp_BBB
_chem_comp.id BBB
_chem_comp.type 'L-peptide'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
BBB N N
BBB CA C
BBB C C
BBB O O
loop_
_chem_comp_alias.comp_id
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
BBB peptide . C

data_comp_NCA
_chem_comp.id NCA
_chem_comp.type 'L-peptide'
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
NCA N N
NCA CA C
NCA C C
NCA O O
loop_
_chem_comp_alias.comp_id
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
NCA peptide . CA

data_link_list
loop_
_chem_link.id
_chem_link.comp_id_1
_chem_link.mod_id_1
_chem_link.group_comp_1
_chem_link.comp_id_2
_chem_link.mod_id_2
_chem_link.group_comp_2
_chem_link.name
TRANS . . peptide . . peptide TRANS
CIS . . peptide . . peptide CIS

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
"""

def make_peptide_monlib():
    monlib = gemmi.MonLib()
    monlib.read_monomer_doc(gemmi.cif.read_string(PEPTIDE_MONLIB))
    return monlib

def make_peptide_structure(name1, name2):
    # C1 at the origin and N2 at 1.33 A. CA1 and CA2 lie on the same side
    # of the C-N bond (omega 0, cis) in this geometry.
    st = gemmi.Structure()
    model = gemmi.Model(1)
    chain = gemmi.Chain("A")
    coords1 = {"N": (-1.3, -0.8, 0.0), "CA": (-0.5, 1.2, 0.0),
               "C": (0.0, 0.0, 0.0), "O": (0.5, -1.0, 0.0)}
    coords2 = {"N": (1.33, 0.0, 0.0), "CA": (1.83, 1.2, 0.0),
               "C": (2.5, 0.0, 0.0), "O": (2.5, -1.2, 0.0)}
    for i, (name, coords) in enumerate(((name1, coords1), (name2, coords2))):
        res = gemmi.Residue()
        res.name = name
        res.seqid = gemmi.SeqId(i + 1, ' ')
        for atom_name, xyz in coords.items():
            atom = gemmi.Atom()
            atom.name = atom_name
            atom.element = gemmi.Element(atom_name[0])
            atom.pos = gemmi.Position(*xyz)
            atom.occ = 1.0
            atom.b_iso = 20.0
            res.add_atom(atom)
        chain.add_residue(res)
    model.add_chain(chain)
    st.add_model(model)
    st.setup_entities()
    return st


class TestMonLibAliases(unittest.TestCase):
    def test_null_alias_does_not_match_empty_atom_name(self):
        monlib = make_peptide_monlib()
        res1 = gemmi.Residue()
        res1.name = 'BBB'  # C is blocked by a null alias
        res2 = gemmi.Residue()
        res2.name = 'AAA'
        # An atom with an empty name must not match the blocked C.
        self.assertIsNone(monlib.match_link(res1, '', '\0', res2, 'N', '\0')[0])
        # Control: the same atom name with an unblocked residue links.
        self.assertIsNotNone(
            monlib.match_link(res2, 'C', '\0', res2, 'N', '\0')[0])

    def test_null_ca_alias_falls_back_to_ca_for_cis(self):
        monlib = make_peptide_monlib()
        st = make_peptide_structure('AAA', 'AAA')
        topo = gemmi.prepare_topology(st, monlib, model_index=0)
        res2 = topo.chain_infos[0].res_infos[1].res
        self.assertEqual([l.link_id for l in topo.links_to_previous(res2)],
                         ['CIS'])
        # Null CA alias on the first residue: CA is still used for omega.
        st = make_peptide_structure('NCA', 'AAA')
        topo = gemmi.prepare_topology(st, monlib, model_index=0)
        res2 = topo.chain_infos[0].res_infos[1].res
        self.assertEqual([l.link_id for l in topo.links_to_previous(res2)],
                         ['CIS'])

    def test_null_ca_alias_on_second_residue_falls_back_to_ca(self):
        monlib = make_peptide_monlib()
        st = make_peptide_structure('AAA', 'NCA')
        topo = gemmi.prepare_topology(st, monlib, model_index=0)
        res2 = topo.chain_infos[0].res_infos[1].res
        self.assertEqual([l.link_id for l in topo.links_to_previous(res2)],
                         ['CIS'])


if __name__ == '__main__':
    unittest.main()
