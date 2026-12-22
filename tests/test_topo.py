#!/usr/bin/env python

import unittest
import gemmi

# Hand-written monomers and links for TestTopoAliases. Only the atoms
# needed for the polymer links exist, and the geometry is idealized.
MONOMERS_CIF = """
data_AAA
_chem_comp.id AAA
_chem_comp.group L-peptide
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
AAA N N
AAA CA C
AAA C C
AAA O O
data_XCN
_chem_comp.id XCN
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XCN N N
XCN CA C
XCN C C
XCN O O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
peptide ? C
data_XNN
_chem_comp.id XNN
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XNN N N
XNN CA C
XNN C C
XNN O O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
peptide ? N
data_CHN
_chem_comp.id CHN
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
CHN N N
CHN C C
CHN C13 C
CHN O O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
peptide C CA
peptide C13 C
data_DA
_chem_comp.id DA
_chem_comp.group DNA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
DA P P
DA "O3'" O
data_XO3
_chem_comp.id XO3
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XO3 P P
XO3 "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
DNA ? "O3'"
data_XPP
_chem_comp.id XPP
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XPP P P
XPP "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
DNA ? P
data_PSA
_chem_comp.id PSA
_chem_comp.group DNA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
PSA PS P
PSA "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
"SDNA/RNA" PS P
data_XP2
_chem_comp.id XP2
_chem_comp.group non-polymer
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XP2 P P
XP2 "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
DNA ? P
RNA "O3'" "O3'"
data_XSP
_chem_comp.id XSP
_chem_comp.group DNA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XSP PS P
XSP "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
DNA "O3'" "O3'"
"SDNA/RNA" PS P
data_XSS
_chem_comp.id XSS
_chem_comp.group SDNA/RNA
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
XSS PS P
XSS "O3'" O
loop_
_chem_comp_alias.group
_chem_comp_alias.atom_id
_chem_comp_alias.atom_id_standard
DNA "O3'" "O3'"
"SDNA/RNA" PS P
data_link_TRANS
_chem_link.id TRANS
_chem_link.comp_id_1 .
_chem_link.comp_id_2 .
_chem_link.group_comp_1 peptide
_chem_link.group_comp_2 peptide
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
TRANS 1 2 C N SING 1.336 0.01
data_link_p
_chem_link.id p
_chem_link.comp_id_1 .
_chem_link.comp_id_2 .
_chem_link.group_comp_1 "DNA/RNA"
_chem_link.group_comp_2 "DNA/RNA"
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
p 1 2 "O3'" P SING 1.607 0.01
"""

SP_LINK_CIF = """
data_link_sp
_chem_link.id sp
_chem_link.comp_id_1 .
_chem_link.comp_id_2 .
_chem_link.group_comp_1 "DNA/RNA"
_chem_link.group_comp_2 "SDNA/RNA"
loop_
_chem_link_bond.link_id
_chem_link_bond.atom_1_comp_id
_chem_link_bond.atom_2_comp_id
_chem_link_bond.atom_id_1
_chem_link_bond.atom_id_2
_chem_link_bond.type
_chem_link_bond.value_dist
_chem_link_bond.value_dist_esd
sp 1 2 "O3'" P SING 1.607 0.01
"""

PEPTIDE_ATOMS = {'AAA': ['N', 'CA', 'C', 'O'],
                 'XCN': ['N', 'CA', 'C', 'O'],
                 'XNN': ['N', 'CA', 'C', 'O'],
                 'CHN': ['N', 'C', 'C13', 'O']}
NUCLEOTIDE_ATOMS = {'DA': ['P', "O3'"],
                    'XO3': ['P', "O3'"],
                    'XPP': ['P', "O3'"],
                    'PSA': ['PS', "O3'"],
                    'XP2': ['P', "O3'"],
                    'XSP': ['PS', "O3'"],
                    'XSS': ['PS', "O3'"]}


def _make_atom(name, pos):
    atom = gemmi.Atom()
    atom.name = name
    atom.element = gemmi.Element(name[0])
    atom.pos = gemmi.Position(*pos)
    return atom


def _make_structure(residues, polymer_type):
    chain = gemmi.Chain('A')
    for i, (name, atoms) in enumerate(residues):
        res = gemmi.Residue()
        res.name = name
        res.seqid = gemmi.SeqId(i + 1, ' ')
        res.entity_type = gemmi.EntityType.Polymer
        for atom in atoms:
            res.add_atom(atom)
        chain.add_residue(res)
    model = gemmi.Model(1)
    model.add_chain(chain)
    st = gemmi.Structure()
    st.add_model(model)
    st.setup_entities()
    for entity in st.entities:
        entity.polymer_type = polymer_type
    return st


def peptide_structure(names):
    residues = []
    for i, name in enumerate(names):
        b = 3.33 * i  # C of residue i to N of residue i+1: 1.33 A
        ca_y = 1.0 if i % 2 == 0 else -1.0  # trans peptide bonds
        pos = [(b, 0, 0), (b + 0.9, ca_y, 0), (b + 2.0, 0, 0),
               (b + 2.0, 1.2, 0)]
        atoms = [_make_atom(n, p) for n, p in zip(PEPTIDE_ATOMS[name], pos)]
        residues.append((name, atoms))
    return _make_structure(residues, gemmi.PolymerType.PeptideL)


def nucleotide_structure(names):
    residues = []
    for i, name in enumerate(names):
        b = 3.0 * i  # O3' of residue i to P of residue i+1: 1.4 A
        pos = [(b, 0, 0), (b + 1.6, 0, 0)]
        atoms = [_make_atom(n, p) for n, p in zip(NUCLEOTIDE_ATOMS[name], pos)]
        residues.append((name, atoms))
    return _make_structure(residues, gemmi.PolymerType.Dna)


def link_ids(topo):
    return [[link.link_id for link in ri.prev]
            for ri in topo.chain_infos[0].res_infos]


class TestTopoAliases(unittest.TestCase):
    def setUp(self):
        self.monlib = gemmi.MonLib()
        self.monlib.read_monomer_doc(gemmi.cif.read_string(MONOMERS_CIF +
                                                           SP_LINK_CIF))

    def topo(self, st):
        return gemmi.prepare_topology(st, self.monlib, model_index=0)

    def test_null_alias_blocks_peptide_c(self):
        # XCN has a null atom_id for the standard C: no link after it,
        # while the link before it (into its N) is still made.
        st = peptide_structure(['AAA', 'XCN', 'AAA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['TRANS'], ['gap']])

    def test_null_alias_blocks_peptide_n(self):
        st = peptide_structure(['AAA', 'XNN', 'AAA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['gap'], ['TRANS']])

    def test_null_alias_blocks_nucleotide_o3p(self):
        st = nucleotide_structure(['DA', 'XO3', 'DA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['p'], ['gap']])

    def test_null_alias_blocks_nucleotide_p(self):
        st = nucleotide_structure(['DA', 'XPP', 'DA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['gap'], ['p']])

    def test_match_link_agrees_with_topology(self):
        st = peptide_structure(['AAA', 'XCN', 'AAA'])
        ch = st[0]['A']
        alt = '\0'
        match = self.monlib.match_link(ch[0], 'C', alt, ch[1], 'N', alt)[0]
        self.assertEqual(match.id, 'TRANS')
        match = self.monlib.match_link(ch[1], 'C', alt, ch[2], 'N', alt)[0]
        self.assertIsNone(match)

    def test_chained_alias_rows_map_each_atom_once(self):
        # CHN has no chem atom CA. Its standard CA is an alias of chem C,
        # and its standard C is an alias of chem C13. Each name must be
        # mapped once: following the alias twice would turn C13 -> C -> CA.
        st = peptide_structure(['AAA', 'CHN', 'AAA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['TRANS'], ['TRANS']])
        pairs = [[x.name for x in bond.atoms] for bond in topo.bonds]
        self.assertEqual(sorted(pairs), [['C', 'N'], ['C13', 'N']])

    def test_sdna_rna_link_after_plain_nucleotide(self):
        st = nucleotide_structure(['DA', 'PSA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['sp']])

    def test_first_nucleotide_alias_group_on_p_side(self):
        # XP2 has two nucleotide alias groups; the first one (DNA) blocks P.
        # Both sides take the first group, as match_link() does.
        st = nucleotide_structure(['DA', 'XP2', 'DA'])
        topo = self.topo(st)
        self.assertEqual(link_ids(topo), [[], ['gap'], ['p']])
        ch = st[0]['A']
        alt = '\0'
        self.assertIsNone(self.monlib.match_link(ch[0], "O3'", alt,
                                                 ch[1], 'P', alt)[0])

    def test_sdna_rna_alias_group_after_another_on_p_side(self):
        # On the P side an SDNA/RNA alias group is used even if it is not
        # the first nucleotide alias group: for XSP (group DNA) and for XSS
        # (group SDNA/RNA). XSP gives sp also with the previous rule.
        for name in ['XSP', 'XSS']:
            st = nucleotide_structure(['DA', name])
            topo = self.topo(st)
            self.assertEqual(link_ids(topo), [[], ['sp']], name)


if __name__ == '__main__':
    unittest.main()
