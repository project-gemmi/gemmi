#!/usr/bin/env python

import os
import unittest
import gemmi

def full_path(filename):
    return os.path.join(os.path.dirname(__file__), filename)

# tests for gemmi/smcif.hpp
class TestRealCif(unittest.TestCase):
    def test_cod_sic(self):
        path = full_path('1011031.cif')
        sic = gemmi.read_small_structure(path)
        self.assertEqual(sic.name, '1011031')
        self.assertEqual(sic.cell.a, 4.358)
        self.assertEqual(sic.cell.alpha, 90.0)
        self.assertEqual(len(sic.sites), 2)
        self.assertEqual(len(sic.get_all_unit_cell_sites()), 8)
        self.assertEqual(4 * sic.sites[1].orth(sic.cell).x, sic.cell.a)

    def test_read_structure_on_small_molecule_cif(self):
        # used to return an empty Structure without any message (#452)
        path = full_path('1011031.cif')
        with self.assertRaisesRegex(RuntimeError, 'read_small_structure'):
            gemmi.read_structure(path)
        block = gemmi.cif.read(path).sole_block()
        with self.assertRaisesRegex(RuntimeError, 'read_small_structure'):
            gemmi.make_structure_from_block(block)

    def test_fen4(self):
        path = full_path('2242624.cif')
        small = gemmi.read_small_structure(path)
        types = small.atom_types
        self.assertEqual(len(types), 2)
        self.assertEqual(types[0].symbol, 'Fe')
        self.assertEqual(types[1].element, gemmi.Element('N'))

    def test_perovskite(self):
        small = gemmi.read_small_structure(full_path('4003024.cif'))
        self.assertEqual(small.spacegroup_hm, 'P m -3 m')
        disorder_groups = [site.disorder_group for site in small.sites]
        self.assertEqual(disorder_groups, [0, 1, 0, 2])

    def test_mgi2(self):
        small = gemmi.read_small_structure(full_path('2013551.cif'))
        for site in small.sites:
            u_eq = small.cell.calculate_u_eq(site.aniso)
            self.assertAlmostEqual(u_eq, site.u_iso, delta=0.00012)

    def check_spacegroup_tags(self, new, legacy):
        template = """data_x
_cell_length_a 10
_cell_length_b 11
_cell_length_c 12
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt {0[0]}
_symmetry_space_group_name_H-M {1[0]}
_space_group_name_Hall {0[1]}
_symmetry_space_group_name_Hall {1[1]}
_space_group_IT_number {0[2]}
_symmetry_Int_Tables_number {1[2]}
"""
        block = gemmi.cif.read_string(template.format(new, legacy)).sole_block()
        small = gemmi.make_small_structure_from_block(block)
        self.assertEqual(small.spacegroup_hm, 'P 21 21 21')
        self.assertEqual(small.spacegroup_hall, 'P 2ac 2ab')
        self.assertEqual(small.spacegroup_number, 19)
        self.assertEqual(small.spacegroup.number, 19)

    def test_new_and_legacy_spacegroup_tags(self):
        p212121 = ("'P 21 21 21'", "'P 2ac 2ab'", '19')
        # new tags take precedence over legacy (_symmetry_*) tags ...
        self.check_spacegroup_tags(new=p212121, legacy=("'P 1'", "'P 1'", '1'))
        # ... unless they have no value
        for null in '?', '.':
            with self.subTest(null=null):
                self.check_spacegroup_tags(new=(null, null, null), legacy=p212121)

    def test_null_symops(self):
        symops = ['x,y,z', '-x+1/2,-y,z+1/2', 'x+1/2,-y+1/2,-z', '-x,y+1/2,-z+1/2']
        for null in '?', '.':
            with self.subTest(null=null):
                block = gemmi.cif.Block('x')
                block.set_pair('_space_group_symop_operation_xyz', null)
                loop = block.init_loop('_symmetry_equiv_pos_', ['as_xyz'])
                for op in symops:
                    loop.add_row([op])
                small = gemmi.make_small_structure_from_block(block)
                self.assertEqual(small.symops, symops)
                self.assertEqual(small.spacegroup.number, 19)

if __name__ == '__main__':
    unittest.main()
