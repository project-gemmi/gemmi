#!/usr/bin/env python

import math
import os
import unittest
import gemmi
from common import full_path, get_path_for_tempfile, assert_numpy_equal, numpy

def compare_maps(self, a, b, atol):
    #print(abs(numpy.array(a) - b).max())
    self.assertTrue(numpy.allclose(a, b, atol=atol, rtol=0))

def compare_asu_data(self, asu_data, data, f, phi):
    asu_dict = {tuple(a.hkl): a.value for a in asu_data}
    data_hkl = data.make_miller_array()
    self.assertEqual(data_hkl.dtype, 'int32')
    if type(data) is gemmi.ReflnBlock:
        data_f = data.make_float_array(f)
        data_phi = data.make_float_array(phi)
    else:
        data_f = data.column_with_label(f).array
        data_phi = data.column_with_label(phi).array
    self.assertTrue(len(data_f) > 100)
    asu_val = numpy.array([asu_dict[tuple(hkl)] for hkl in data_hkl])
    self.assertTrue(numpy.allclose(data_f, abs(asu_val), atol=1e-4, rtol=0))
    x180 = abs(180 - abs(data_phi - numpy.angle(asu_val, deg=True)))
    self.assertTrue(numpy.allclose(x180, 180, atol=6e-2, rtol=0.))

def fft_test(self, data, f, phi, size, order=gemmi.AxisOrder.XYZ):
    if numpy is None:
        return
    self.assertTrue(data.data_fits_into(size))
    grid_full = data.get_f_phi_on_grid(f, phi, size, half_l=False, order=order)
    self.assertEqual(grid_full.axis_order, order)
    array_full = grid_full.array
    map1 = gemmi.transform_f_phi_grid_to_map(grid_full)
    self.assertEqual(map1.axis_order, order)
    map2 = numpy.fft.ifftn(array_full.conj())
    map2 = numpy.real(map2) * (map2.size / grid_full.unit_cell.volume)
    compare_maps(self, map1, map2, atol=1e-6)
    map3 = data.transform_f_phi_to_map(f, phi, size, order=order)
    compare_maps(self, map1, map3, atol=6e-7)

    grid2 = gemmi.transform_map_to_f_phi(map1, half_l=False)
    self.assertFalse(grid2.half_l)
    self.assertEqual(grid2.axis_order, order)
    compare_maps(self, grid2, array_full, atol=2e-4)
    if grid2.axis_order != gemmi.AxisOrder.ZYX:
        compare_asu_data(self, grid2.prepare_asu_data(), data, f, phi)
    grid_half = data.get_f_phi_on_grid(f, phi, size, half_l=True, order=order)
    if order == gemmi.AxisOrder.ZYX:  # half_l+ZYX not supported yet
        return
    grid3 = gemmi.transform_map_to_f_phi(map1, half_l=True)
    self.assertTrue(grid3.half_l)
    self.assertEqual(grid3.axis_order, order)
    compare_maps(self, grid3, grid_half, atol=2e-4)
    compare_asu_data(self, grid3.prepare_asu_data(), data, f, phi)

    asu_data = grid_full.prepare_asu_data()
    back_grid = asu_data.get_f_phi_on_grid(size, half_l=False, order=order)
    compare_maps(self, back_grid, grid_full, atol=4e-5)

    asu_data = grid3.prepare_asu_data()
    back_grid = asu_data.get_f_phi_on_grid(size, half_l=True, order=order)
    compare_maps(self, back_grid, grid3, atol=5e-5)

    asu_data = data.get_f_phi(f, phi)
    compare_asu_data(self, asu_data, data, f, phi)
    hkl_grid = asu_data.get_f_phi_on_grid(size, order=order)
    compare_maps(self, hkl_grid, grid_full, atol=1e-4)
    if order != gemmi.AxisOrder.ZYX:
        m1 = gemmi.transform_f_phi_grid_to_map(hkl_grid)
        m2 = asu_data.transform_f_phi_to_map(exact_size=size)
        compare_maps(self, m1, m2, atol=1e-6)


class TestMtz(unittest.TestCase):
    def test_read_write(self):
        path = full_path('5e5z.mtz')
        mtz = gemmi.read_mtz_file(path)
        self.assertEqual(mtz.spacegroup.hm, 'P 1 21 1')
        out_name = get_path_for_tempfile()
        mtz.write_to_file(out_name)
        mtz_bytes = mtz.write_to_bytes()
        with open(out_name, 'rb') as f:
            self.assertEqual(mtz_bytes, f.read())
        mtz2 = gemmi.read_mtz_file(out_name)
        mtz3 = gemmi.read_mtz_file(out_name, with_data=False)
        os.remove(out_name)
        self.assertEqual(mtz2.spacegroup.hm, 'P 1 21 1')
        self.assertEqual(mtz3.spacegroup.hm, 'P 1 21 1')
        if numpy is not None:
            assert_numpy_equal(self, mtz.array, mtz2.array)
            self.assertEqual(mtz3.array.shape, (0, 8))

    def test_remove_and_add_column(self):
        path = full_path('5e5z.mtz')
        col_name = 'FREE'
        mtz = gemmi.read_mtz_file(path)
        col = mtz.column_with_label(col_name)
        col_idx = col.idx
        ncol = len(mtz.columns)
        if numpy is None:
            return
        arr = col.array.copy()
        mtz_data = mtz.array.copy()
        self.assertEqual(mtz_data.shape, (mtz.nreflections, ncol))
        mtz.remove_column(col_idx)
        self.assertEqual(len(mtz.columns), ncol-1)
        self.assertEqual(mtz.array.shape,
                         (mtz.nreflections, ncol-1))
        col = mtz.add_column(col_name, 'I', dataset_id=0, pos=col_idx)
        col.array[:] = arr
        assert_numpy_equal(self, mtz_data, mtz.array)

    def asu_data_test(self, grid):
        asu = grid.prepare_asu_data()
        d = asu.make_d_array()
        asu2 = gemmi.ComplexAsuData(asu.unit_cell,
                                    asu.spacegroup,
                                    asu.miller_array[d > 2.5],
                                    asu.value_array[d > 2.5])
        ngrid = asu2.transform_f_phi_to_map(sample_rate=1.5)
        hkl_grid = asu2.get_f_phi_on_grid([ngrid.nu, ngrid.nv, ngrid.nw])
        alt_ngrid = gemmi.transform_f_phi_grid_to_map(hkl_grid)
        compare_maps(self, ngrid, alt_ngrid, atol=1e-6)

    def test_f_phi_grid(self):
        path = full_path('5wkd_phases.mtz.gz')
        mtz = gemmi.read_mtz_file(path)
        size = mtz.get_size_for_hkl()
        for half_l in (False, True):
            grid1 = mtz.get_f_phi_on_grid('FWT', 'PHWT', size, half_l=half_l)
            grid2 = mtz.get_f_phi_on_grid('FWT', 'PHWT', size, half_l=half_l,
                                          order=gemmi.AxisOrder.ZYX)
            if numpy is None:
                continue
            array1 = grid1.array
            array2 = grid2.array
            self.assertTrue((array2 == array1.transpose(2,1,0)).all())
            self.asu_data_test(grid1)

        fft_test(self, mtz, 'FWT', 'PHWT', size)
        fft_test(self, mtz, 'FWT', 'PHWT', size, order=gemmi.AxisOrder.ZYX)

    def test_value_grid(self):
        #path = full_path('5wkd_phases.mtz.gz')
        path = full_path('5e5z.mtz')
        mtz = gemmi.read_mtz_file(path)
        size = mtz.get_size_for_hkl()
        if numpy is None:
            return
        asu = gemmi.ReciprocalAsu(mtz.spacegroup)
        mtz_data = mtz.array
        fp_idx = mtz.column_labels().index('FP')
        fp_map = {}
        for row in mtz_data:
            fp_map[tuple(row[0:3])] = row[fp_idx]
        for order in (gemmi.AxisOrder.XYZ, gemmi.AxisOrder.ZYX):
            for half_l in (True, False):
                grid = mtz.get_value_on_grid('FP', size,
                                             half_l=half_l, order=order)
                counter = 0
                for point in grid:
                    hkl = grid.to_hkl(point)
                    value = fp_map.get(tuple(hkl))
                    if asu.is_in(hkl):
                        if value is not None:
                            self.assertTrue(point.value == value
                                            or (numpy.isnan(point.value)
                                                and numpy.isnan(value)))
                            counter += 1
                        else:
                            self.assertEqual(point.value, 0.)
                    else:
                        self.assertIsNone(value)
                self.assertEqual(counter, mtz_data.shape[0])

    def test_batch_headers(self):
        b = gemmi.Mtz.Batch()
        self.assertEqual(b.ints[12], 0)
        b.ints[12] = 555
        self.assertEqual(b.ints[12], 555)
        self.assertEqual(b.floats[3], 0)
        b.floats[3] = 1234.5
        self.assertEqual(b.floats[3], 1234.5)
        another_batch = gemmi.Mtz.Batch()
        another_batch.ints = b.ints
        self.assertEqual(another_batch.ints[12], 555)
        another_batch.floats = b.floats
        self.assertEqual(another_batch.floats[3], 1234.5)


class TestSfMmcif(unittest.TestCase):
    def test_reading(self):
        doc = gemmi.cif.read(full_path('r5wkdsf.ent'))
        rblock = gemmi.as_refln_blocks(doc)[0]
        self.assertEqual(rblock.spacegroup.hm, 'C 1 2 1')

        size = rblock.get_size_for_hkl()
        for order in (gemmi.AxisOrder.XYZ, gemmi.AxisOrder.ZYX):
            fft_test(self, rblock, 'pdbx_FWT', 'pdbx_PHWT', size)

    def test_scaling(self):
        doc = gemmi.cif.read(full_path('r5wkdsf.ent'))
        rblock = gemmi.as_refln_blocks(doc)[0]
        fobs_data = rblock.get_value_sigma('F_meas_au', 'F_meas_sigma_au')
        if numpy:
            self.assertEqual(fobs_data.value_array.shape, (367, 2))

        # without mask
        fc_data = rblock.get_f_phi('F_calc_au', 'phase_calc')
        scaling = gemmi.Scaling(fc_data.unit_cell, fc_data.spacegroup)
        scaling.prepare_points(fc_data, fobs_data)
        scaling.fit_isotropic_b_approximately()
        scaling.fit_parameters()
        #print(scaling.k_overall, scaling.b_overall)
        scaling.scale_data(fc_data)

        # with mask
        # TODO
        #fc_data = rblock.get_f_phi('F_calc_au', 'phase_calc')
        #st = gemmi.read_structure(full_path('5wkd.pdb'))
        #fmask = ...

class TestBinner(unittest.TestCase):
    def test_binner(self):
        path = full_path('5e5z.mtz')
        def check_limits_17(limits):
            self.assertEqual(len(limits), 17)
            self.assertAlmostEqual(limits[10], 0.27026277234462415)
        mtz = gemmi.read_mtz_file(path)
        binner = gemmi.Binner()
        method = gemmi.Binner.Method.Dstar3
        binner.setup(17, method, mtz)
        check_limits_17(binner.limits)
        self.assertEqual(binner.size, 17)
        binner = gemmi.Binner()
        binner.setup(17, method, mtz, cell=mtz.cell)
        check_limits_17(binner.limits)
        self.assertEqual(binner.get_bin([3,3,3]), 9)
        if numpy is None:
            return
        binner.setup(17, method, mtz.make_miller_array(), cell=mtz.cell)
        check_limits_17(binner.limits)
        binner.setup_from_1_d2(17, method, mtz.make_1_d2_array(), mtz.cell)
        check_limits_17(binner.limits)
        hkls = [[0,0,1], [3,3,3], [10,10,10]]
        bins = [0,9,16]
        # TODO: remove explicit call to numpy.array after this is implemented:
        # https://github.com/wjakob/nanobind/discussions/327
        self.assertEqual(list(binner.get_bins(numpy.array(hkls))), bins)
        # TODO: remove explicit call to numpy.array, as above
        inv_d2 = numpy.array([mtz.cell.calculate_1_d2(h) for h in hkls])
        self.assertEqual(list(binner.get_bins_from_1_d2(inv_d2)), bins)

class TestMerging(unittest.TestCase):
    @unittest.skipIf(numpy is None, 'requires NumPy')
    def test_merged_i_over_sigma(self):
        doc = gemmi.cif.read(full_path('cc12-hkl.cif'))
        intens = gemmi.Intensities()
        intens.import_refln_block(gemmi.as_refln_blocks(doc)[0])
        intens.prepare_for_merging(gemmi.DataType.Anomalous)
        merged = intens.merged(gemmi.DataType.Anomalous)
        values = merged.value_array
        sigmas = merged.sigma_array
        # the means of the merged data, whatever use_weights is
        for letter in 'YUX':
            stats = intens.calculate_merging_stats(None, use_weights=letter)[0]
            self.assertEqual(stats.unique_refl, len(merged))
            self.assertAlmostEqual(stats.mean_i(), values.mean(), delta=1e-9)
            self.assertAlmostEqual(stats.mean_sigma(), sigmas.mean(), delta=1e-9)
            self.assertAlmostEqual(stats.mean_i_over_sigma(),
                                   (values / sigmas).mean(), delta=1e-9)

    def test_reading(self):
        doc = gemmi.cif.read(full_path('cc12-hkl.cif'))
        rblock = gemmi.as_refln_blocks(doc)[0]
        intens = gemmi.Intensities()
        intens.import_refln_block(rblock)
        intens.prepare_for_merging(gemmi.DataType.Anomalous)
        self.assertEqual(len(intens), 12)
        self.assertEqual(intens.spacegroup.xhm(), 'P 2 3')
        y_stats = intens.calculate_merging_stats(None, use_weights='Y')[0]
        u_stats = intens.calculate_merging_stats(None, use_weights='U')[0]
        x_stats = intens.calculate_merging_stats(None, use_weights='X')[0]
        self.assertEqual(y_stats.all_refl, 12)
        self.assertEqual(y_stats.unique_refl, 2)
        self.assertEqual(y_stats.stats_refl, 2)
        # value from the wiki and from 'xdscc12 -w'
        self.assertAlmostEqual(u_stats.cc_half(), 0.94582, delta=5e-6)
        # values from "mrfana -noice -n 1"
        self.assertAlmostEqual(y_stats.r_merge(), 0.3214, delta=5e-5)
        self.assertAlmostEqual(y_stats.r_meas(), 0.3520, delta=5e-5)
        self.assertAlmostEqual(y_stats.r_pim(), 0.1437, delta=5e-5)
        # values from iotbx.merging_statistics n_bins=1
        self.assertAlmostEqual(x_stats.r_merge(), 0.312, delta=5e-4)
        self.assertAlmostEqual(x_stats.r_meas(), 0.342, delta=5e-4)
        self.assertAlmostEqual(x_stats.r_pim(), 0.139, delta=5e-4)
        # 'N' is an alias of 'U'
        n_stats = intens.calculate_merging_stats(None, use_weights='N')[0]
        for name in ['r_merge', 'r_meas', 'r_pim', 'cc_half']:
            self.assertEqual(getattr(n_stats, name)(),
                             getattr(u_stats, name)())
        # other letters are rejected
        for letter in 'Qy':
            with self.assertRaises(RuntimeError):
                intens.calculate_merging_stats(None, use_weights=letter)
        intens.merge_in_place(gemmi.DataType.Mean)
        self.assertEqual(len(intens), 2)

    @unittest.skipIf(numpy is None, 'requires NumPy')
    def test_set_data_skips_invalid(self):
        cell = gemmi.UnitCell(50, 60, 70, 90, 90, 90)
        sg = gemmi.SpaceGroup('P 1')
        inf = float('inf')
        nan = float('nan')
        values = [10., 11., nan, inf, -inf, 12., 13., 14., 15.]
        sigmas = [1., 1., 1., 1., 1., 0., -1., nan, inf]
        hkl = numpy.array([[1, 0, 0]] * len(values), dtype=numpy.int32)
        intens = gemmi.Intensities()
        intens.set_data(cell, sg, hkl, numpy.array(values),
                        numpy.array(sigmas))
        self.assertEqual(list(intens.value_array), [10., 11.])

class TestConversion(unittest.TestCase):
    @unittest.skipIf(numpy is None, "NumPy not installed.")
    def test_mtz2cif_long_numbers(self):
        mtz = gemmi.read_mtz_file(full_path('5e5z.mtz'))
        data = numpy.array(mtz, copy=True)
        col_i = mtz.column_labels().index('I')
        col_sigi = mtz.column_labels().index('SIGI')
        data[:, col_i] = -3.4e38   # 44 characters with .3f
        data[:, col_sigi] = 1e30
        mtz.set_data(data)
        m2c = gemmi.MtzToCif()
        m2c.spec_lines = ['H H index_h', 'K H index_k', 'L H index_l',
                          'I J intensity_meas .3f',
                          'SIGI Q intensity_sigma .40e']
        cif_string = m2c.write_cif_to_string(mtz)
        block = gemmi.cif.read_string(cif_string).sole_block()
        for tag, value, length in [('intensity_meas', -3.4e38, 44),
                                   ('intensity_sigma', 1e30, 46)]:
            values = list(block.find_values('_refln.' + tag))
            self.assertEqual(len(values), mtz.nreflections)
            for v in values:
                self.assertEqual(len(v), length)
                self.assertAlmostEqual(float(v) / value, 1.0, places=6)
        # %8.4f of 1e300 does not fit in the 256-byte line buffer
        mtz.set_cell_for_all(gemmi.UnitCell(1e300, 10, 10, 90, 90, 90))
        with self.assertRaises(RuntimeError):
            m2c.write_cif_to_string(mtz)

    def test_4aap(self):
        def check_metadata(o, d):
            self.assertEqual(o.spacegroup.hm, 'P 32 2 1')
            self.assertEqual(o.cell.a, 68.575)
            self.assertEqual(d.cell.gamma, 120)
            self.assertEqual(d.wavelength, 0.97)
        doc = gemmi.cif.read(full_path('4aap-sf-subset.cif'))
        (rblock,) = gemmi.as_refln_blocks(doc)
        check_metadata(rblock, rblock)
        self.assertTrue(rblock.is_merged())
        mtz = gemmi.CifToMtz().convert_block_to_mtz(rblock)
        check_metadata(mtz, mtz.datasets[1])
        cif_string = gemmi.MtzToCif().write_cif_to_string(mtz)
        doc_out = gemmi.cif.read_string(cif_string)
        (rblock_out,) = gemmi.as_refln_blocks(doc_out)
        self.assertEqual(rblock.default_loop.tags[3:],
                         rblock_out.default_loop.tags)
        check_metadata(rblock_out, rblock_out)
        def cif_floats(rb, tag):
            return [float(x) if x != '?' else 8008.8008  # (arbitrary number)
                    for x in rb.block.find_values(tag)]
        tag = '_refln.phase_calc'
        self.assertEqual(cif_floats(rblock, tag), cif_floats(rblock_out, tag))
        tag = '_refln.pdbx_HL_A_iso'
        self.assertEqual(cif_floats(rblock, tag), cif_floats(rblock_out, tag))
        d1 = mtz.row_as_dict((7, 5, -1))
        self.assertEqual(d1['K'], 5)  # just to check row_as_dict()
        self.assertAlmostEqual(d1['FC'], 22.7, delta=1e-5)
        self.assertAlmostEqual(d1['PHIC'], 91.1, delta=1e-5)

        # test phase shift
        mtz.expand_to_p1()
        self.assertEqual(mtz.row_as_dict((7, 5, -1)), d1)
        mtz.ensure_asu()
        # (75-1) is not in P1 asu, we get Friedel mate
        self.assertEqual(mtz.row_as_dict((7, 5, -1)), {})
        d2 = mtz.row_as_dict((-7, -5, 1))
        self.assertAlmostEqual(d2['FC'], 22.7, delta=1e-5)
        self.assertAlmostEqual(d2['PHIC'], 360-91.1, delta=1e-5)
        self.assertAlmostEqual(d2['HLA'], d1['HLA'], delta=1e-5)
        self.assertAlmostEqual(d2['HLB'], -d1['HLB'], delta=1e-5)
        self.assertAlmostEqual(d2['HLC'], d1['HLC'], delta=1e-5)
        self.assertAlmostEqual(d2['HLD'], -d1['HLD'], delta=1e-5)
        # Expanding mtz file with SFTOOLS from CCP4 (command EXPAND)
        # and cctbx (miller_array.expand_to_p1().map_to_asu()) gives
        # different phases (and H-L coefficients) for some reflections,
        # including (-12, 5, 1).
        # Here we agree with cctbx (which gives PHIC -28.9).
        d3 = mtz.row_as_dict((-12, 5, 1))
        self.assertAlmostEqual(d3['FC'], 22.7, delta=1e-5)
        self.assertAlmostEqual(d3['PHIC'], 360-28.9, delta=1e-5)
        self.assertAlmostEqual(d3['HLA'], -5.28884, delta=1e-5)
        self.assertAlmostEqual(d3['HLB'], 10.0395, delta=1e-4)
        self.assertAlmostEqual(d3['HLC'], 1.53099, delta=1e-5)
        self.assertAlmostEqual(d3['HLD'], 4.64824, delta=1e-5)

    @staticmethod
    def make_old_style_rblock(rows, values=('intensity_meas', 'intensity_sigma'),
                              hm='P 1 21 1', wavelengths=(0.98,)):
        # each row: crystal_id wavelength_id scale_group_code h k l values...
        tags = ['crystal_id', 'wavelength_id', 'scale_group_code',
                'index_h', 'index_k', 'index_l'] + list(values)
        text = '\n'.join(
            ['data_test',
             '_cell.length_a 50', '_cell.length_b 60', '_cell.length_c 70',
             '_cell.angle_alpha 90', '_cell.angle_beta 90',
             '_cell.angle_gamma 90',
             "_symmetry.space_group_name_H-M '%s'" % hm,
             'loop_',
             '_diffrn_radiation_wavelength.id',
             '_diffrn_radiation_wavelength.wavelength'] +
            ['%d %g' % (n, w) for n, w in enumerate(wavelengths, start=1)] +
            ['loop_'] + ['_refln.' + tag for tag in tags] + rows)
        (rblock,) = gemmi.as_refln_blocks(gemmi.cif.read_string(text))
        return rblock

    # (-1 2 -3) is equivalent to (1 2 3) in P 1 21 1
    UNMERGED_ROWS = ['1 1 1 1 2 3 100 10', '1 1 1 1 2 3 110 11',
                     '1 1 1 -1 2 -3 90 9',
                     '1 1 1 2 0 1 50 5', '1 1 1 2 0 1 55 6']

    def test_unmerged_data_in_refln(self):
        # Some SF mmCIF files (e.g. 1VLY and 3E0Z) have unmerged data
        # in _refln, with "old-style" tags only.
        rows = self.UNMERGED_ROWS
        cif2mtz = gemmi.CifToMtz()
        messages = []
        mtz = cif2mtz.auto_convert_block_to_mtz(
            self.make_old_style_rblock(rows), messages.append)
        # only unmerged MTZ has batches
        self.assertTrue(mtz.batches)
        self.assertEqual(mtz.nreflections, 5)
        self.assertEqual([col.label for col in mtz.columns],
                         ['H', 'K', 'L', 'M/ISYM', 'BATCH', 'I', 'SIGI'])
        self.assertEqual(messages, ['Note: data in test is read as unmerged'
                                    ' (5 HKLs, 2 unique under symmetry).'])

        # mode 'n' writes merged MTZ, as before
        messages = []
        mtz = cif2mtz.auto_convert_block_to_mtz(
            self.make_old_style_rblock(rows), messages.append, mode='n')
        self.assertFalse(mtz.batches)
        self.assertEqual(mtz.nreflections, 5)
        self.assertEqual(messages, [])

        # if other tags are present, the data is not converted, only a warning
        messages = []
        values = ['intensity_meas', 'intensity_sigma', 'F_calc']
        mtz = cif2mtz.auto_convert_block_to_mtz(
            self.make_old_style_rblock([row + ' 7.0' for row in rows], values),
            messages.append)
        self.assertFalse(mtz.batches)
        self.assertEqual(messages, ['Warning: in test, out of 5 HKLs,'
                                    ' only 2 are unique under symmetry'])

    def test_unmerged_data_in_refln_wavelength(self):
        def get_wavelengths(mtz):
            self.assertTrue(mtz.batches)
            self.assertEqual(len(mtz.datasets), 2)
            return [mtz.datasets[1].wavelength] + [b.wavelength for b in mtz.batches]

        rblock = self.make_old_style_rblock(self.UNMERGED_ROWS)
        cif2mtz = gemmi.CifToMtz()
        for w in get_wavelengths(cif2mtz.auto_convert_block_to_mtz(rblock)):
            self.assertAlmostEqual(w, 0.98, delta=1e-6)
        cif2mtz.force_unmerged = True
        for w in get_wavelengths(cif2mtz.convert_block_to_mtz(rblock)):
            self.assertAlmostEqual(w, 0.98, delta=1e-6)
        cif2mtz.wavelength = 1.5
        for w in get_wavelengths(cif2mtz.convert_block_to_mtz(rblock)):
            self.assertAlmostEqual(w, 1.5, delta=1e-6)
        cif2mtz.force_unmerged = False
        for w in get_wavelengths(cif2mtz.auto_convert_block_to_mtz(rblock)):
            self.assertAlmostEqual(w, 1.5, delta=1e-6)
        mtz = cif2mtz.convert_block_to_mtz(rblock)
        self.assertFalse(mtz.batches)
        self.assertAlmostEqual(mtz.datasets[1].wavelength, 1.5, delta=1e-6)

        # which of the two wavelengths was used is not known
        rblock = self.make_old_style_rblock(self.UNMERGED_ROWS,
                                            wavelengths=(0.98, 1.1))
        mtz = gemmi.CifToMtz().auto_convert_block_to_mtz(rblock)
        self.assertEqual(get_wavelengths(mtz), [0, 0])

    def test_merged_data_similar_to_unmerged(self):
        # HKLs repeat under symmetry, but it isn't unmerged data
        def check(rblock, labels, nunique, hint=True):
            nrow = rblock.default_loop.length()
            messages = []
            mtz = gemmi.CifToMtz().auto_convert_block_to_mtz(rblock, messages.append)
            self.assertFalse(mtz.batches)
            self.assertEqual(mtz.nreflections, nrow)
            self.assertEqual(mtz.column_labels(), ['H', 'K', 'L'] + labels)
            expected = ['Warning: in test, out of %d HKLs, only %d are unique'
                        ' under symmetry' % (nrow, nunique)]
            if hint:
                expected.append('Possibly unmerged data - '
                                'you may use option --refln-to=unmerged')
            self.assertEqual(messages, expected)

        def check_unmerged(rblock):
            mtz = gemmi.CifToMtz().auto_convert_block_to_mtz(rblock)
            self.assertTrue(mtz.batches)

        # no intensities
        check(self.make_old_style_rblock(['1 1 1 1 2 3 o', '1 1 1 1 2 3 o'],
                                         values=['status']),
              ['FreeR_flag'], 1, hint=False)

        # old-style anomalous data with both mates of a centric reflection
        rows = ['1 1 1 1 2 3 100 10', '1 1 1 -1 -2 -3 110 11',
                '1 1 1 1 2 0 50 5', '1 1 1 -1 -2 0 55 6']
        ortho = 'P 21 21 21'
        check(self.make_old_style_rblock(rows, hm=ortho), ['IMEAN', 'SIGIMEAN'], 2)
        # a pair of mates and one more observation
        for hkl in '1 2 0', '-1 -2 0', '1 -2 0':
            check_unmerged(self.make_old_style_rblock(
                rows + ['1 1 1 %s 60 6' % hkl], hm=ortho))
        # equivalent, but not Friedel mates
        check_unmerged(self.make_old_style_rblock(
            rows[:3] + ['1 1 1 1 -2 0 55 6'], hm=ortho))

        # two or more merged datasets in one loop
        for second in '2 1 1', '1 2 1', '1 1 2':
            rows = [ids + hkl_val for ids in ('1 1 1', second)
                    for hkl_val in (' 1 2 3 100 10', ' 2 0 1 50 5')]
            check(self.make_old_style_rblock(rows), ['IMEAN', 'SIGIMEAN'], 2)
            check_unmerged(self.make_old_style_rblock(
                rows + [second + ' 1 2 3 110 11']))

        # rows without observations
        rows = ['1 1 1 1 2 3 o 100 10', '1 1 1 -1 2 -3 x ? ?',
                '1 1 1 2 0 1 o 50 5', '1 1 1 2 0 1 x . .']
        values = ['status', 'intensity_meas', 'intensity_sigma']
        check(self.make_old_style_rblock(rows, values),
              ['FreeR_flag', 'IMEAN', 'SIGIMEAN'], 2)
        check_unmerged(self.make_old_style_rblock(
            rows + ['1 1 1 1 2 3 o 110 11'], values))

        # exact copies of rows
        rows = ['1 1 1 %d 2 3 %d 10' % (h, 100 + h) for h in range(8)]
        check(self.make_old_style_rblock(rows + rows[:1], hm=ortho),
              ['IMEAN', 'SIGIMEAN'], 8)
        check(self.make_old_style_rblock(rows + rows, hm=ortho),
              ['IMEAN', 'SIGIMEAN'], 8)

        # only a small fraction (below 3%) of reflections is repeated
        rows = ['1 1 1 %d 2 3 %d 10' % (h, 100 + h) for h in range(96)]
        repeats = ['1 1 1 %d -2 -3 99 9' % h for h in range(1, 5)]
        check(self.make_old_style_rblock(rows + repeats[:2], hm=ortho),
              ['IMEAN', 'SIGIMEAN'], 96)
        check_unmerged(self.make_old_style_rblock(rows + repeats, hm=ortho))

    # flake8: noqa: E501
    def test_history_parsing(self):
        h1 = ['From AIMLESS, version 0.8.2, run on  1/ 3/2025 at 17:08:11',
              'REBATCH: run at 13:22:06 on  8/ 5/17',
              'From POINTLESS, version 1.11.1, run on  8/ 5/2017 at 13:22:06',
              'From DIALS 1.5.1-gf72becc3-release, run on 08/05/2017 at 12:22:05']
        (aimless, dials, g) = gemmi.get_software_from_mtz_history(h1)
        def check_sw(item, name, ver, classification):
            self.assertEqual(item.name, name)
            self.assertEqual(item.version, ver)
            self.assertEqual(item.classification, classification)
        classif = gemmi.SoftwareItem.Classification
        check_sw(aimless, 'AIMLESS', '0.8.2', classif.DataScaling)
        check_sw(dials, 'DIALS', '1.5.1-gf72becc3-release', classif.DataReduction)
        self.assertEqual(g.name, 'gemmi')
        self.assertEqual(g.classification, classif.DataExtraction)
        h2 = ['From XDS VERSION Jan 31, 2020  BUILT=20200417, run on 03/11/2020 at 17:27:55',
              'From POINTLESS, version 1.12.2, run on  3/11/2020 at 18:27:54']
        (xds, g) = gemmi.get_software_from_mtz_history(h2)
        check_sw(xds, 'XDS', 'Jan 31, 2020', classif.DataReduction)
        h3 = ['From STARANISO version: 2.3.80 (21-Oct-2021) on Sat, 23 Oct 2021 17:11:15 +0200.',
              "Signal_type = 'local <I/sigmaI>', signal_threshold = 1.20,",
              'averaging_radius = 0.1055/Ang.',
              'B=(  7.2464, 20.9790,  1.3204,  0.0000, -3.0933,  0.0000); g=6.06746E-01',
              'From XIA2 0.6.475-g7ac7bb6b-dials-2.2, run on 06/04/2021 at 19:34:04',
              'From FREERFLAG  6/ 4/2021 21:34:03 with fraction 0.050',
              'From FREERFLAG  6/ 4/2021 21:34:03 with fraction 0.050',
              'cctbx.french_wilson analysis',
              'From AIMLESS, version 0.7.4, run on  6/ 4/2021 at 21:33:58',
              'From SORTMTZ  6/ 4/2021 21:33:55  using keys: H K L M/ISYM BATCH',
              'From XDS VERSION Feb 5, 2021  BUILT=20210323, run on 06/04/2021 at 19:33:54',
              'From POINTLESS, version 1.12.8, run on  6/ 4/2021 at 21:33:53']
        (aimless, xds, g) = gemmi.get_software_from_mtz_history(h3)
        check_sw(xds, 'XDS', 'Feb 5, 2021', classif.DataReduction)
        check_sw(aimless, 'AIMLESS', '0.7.4', classif.DataScaling)
        h4 = ['From SCALA: run at 16:32:41 on 10/ 8/10']
        (scala, g) = gemmi.get_software_from_mtz_history(h4)
        check_sw(scala, 'SCALA', '', classif.DataScaling)
        h5 = ['From FREERFLAG, 21/ 3/97 12:34:50 with fraction 0.050',
              'From MTZUTILS, 21/ 3/97 12:34:45 after history:',
              'From TRUNCATE, 21/ 3/97 12:34:44',
              'SCALA: run at 12:34:33 on 21/ 3/97',
              'From SORTMTZ, 21/ 3/97 10:36:28  using keys: H K L M/ISYM BATCH',
              'From REINDEX, 21/ 3/97 10:36:25',
              'From SORTMTZ, 21/ 3/97 10:36:23  using keys: H K L M/ISYM BATCH',
              'From MOSFLM run on 20/ 3/97                                                    \x00',
              'From TRUNCATE, 21/ 3/97 12:34:44',
              'SCALA: run at 12:34:33 on 21/ 3/97',
              'From SORTMTZ, 21/ 3/97 10:36:28  using keys: H K L M/ISYM BATCH',
              'From REINDEX, 21/ 3/97 10:36:25',
              'From SORTMTZ, 21/ 3/97 10:36:23  using keys: H K L M/ISYM BATCH',
              'From MOSFLM run on 20/ 3/97                                                    \x00',
              'data from CAD on 21/ 3/97                                                      \x00']
        (scala, mosflm, g) = gemmi.get_software_from_mtz_history(h5)
        check_sw(scala, 'SCALA', '', classif.DataScaling)
        check_sw(mosflm, 'MOSFLM', '', classif.DataReduction)

class TestXdsAscii(unittest.TestCase):
    def test_item_iset_out_of_range(self):
        def xds_ascii(item_iset, nlines):
            # 7 columns: H, K, L, IOBS, SIGMA(IOBS), an extra column, ISET
            lines = ["!FORMAT=XDS_ASCII    MERGE=TRUE    FRIEDEL'S_LAW=TRUE",
                     '!NUMBER_OF_ITEMS_IN_EACH_DATA_RECORD=7',
                     '!ITEM_H=1', '!ITEM_K=2', '!ITEM_L=3', '!ITEM_IOBS=4',
                     '!ITEM_SIGMA(IOBS)=5', '!ITEM_ISET=%d' % item_iset,
                     '!END_OF_HEADER']
            lines += ['%6d%6d%6d 1.000E+02 1.000E+01 9.9 1' % (i, 1, 2)
                      for i in range(nlines)]
            return '\n'.join(lines + ['!END_OF_DATA', ''])
        path = get_path_for_tempfile(suffix='.HKL')
        try:
            with open(path, 'w') as f:
                f.write(xds_ascii(7, 3))
            xds = gemmi.read_xds_ascii(path)
            self.assertEqual(xds.data_size, 3)
            if numpy is not None:  # iset_array needs NumPy
                self.assertEqual(list(xds.iset_array), [1, 1, 1])
            # ITEM_ISET beyond the end of data lines: an error, not a loop
            # up to ITEM_ISET for every line (that took seconds per line)
            with open(path, 'w') as f:
                f.write(xds_ascii(2000000000, 100))
            with self.assertRaises(RuntimeError):
                gemmi.read_xds_ascii(path)
        finally:
            os.remove(path)

class TestReciprocalGrid(unittest.TestCase):
    @unittest.skipIf(numpy is None, 'requires NumPy')
    def test_array_conversion(self):
        grid = gemmi.ReciprocalComplexGrid(4, 4, 4)
        expected_dtype = numpy.complex64
        self.assertEqual(grid.array.dtype, expected_dtype)
        new_val = 0+0j
        if numpy.__version__[:2] == '1.':
            possible_copy_values = [True, False]
        else:
            possible_copy_values = [None, True, False]
        for dtype in [None, numpy.complex64]:
            for copy in possible_copy_values:
                arr = numpy.array(grid, dtype=dtype, copy=copy)
                self.assertEqual(arr.dtype, expected_dtype,
                                 msg=f'for {dtype=} {copy=} {new_val=}, {grid.array[0,0,0]=}')
                new_val += 1+1j
                arr[0,0,0] = new_val
                grid_changed = (grid.array[0,0,0] == new_val)
                self.assertEqual(grid_changed, not copy,
                                 msg=f'for {dtype=} {copy=} {new_val=}, {grid.array[0,0,0]=}')

    @unittest.skipIf(numpy is None, 'requires NumPy')
    def test_transform_f_phi_to_map_with_odd_exact_size(self):
        # map -> (F, phi) -> map at the same exact size, odd sizes included
        cell = gemmi.UnitCell(23, 27, 31, 90, 90, 90)
        waves = [(1, 0, 0, 0.3), (0, 2, 1, 1.1), (3, -1, 2, 2.0), (-2, 3, -3, 0.7)]
        for size in ([10, 12, 14], [10, 12, 13], [9, 11, 13], [9, 11, 14]):
            u, v, w = numpy.meshgrid(*[numpy.arange(n) / n for n in size],
                                     indexing='ij')
            arr = sum(numpy.cos(2 * numpy.pi * (h * u + k * v + l * w) + p)
                      for h, k, l, p in waves).astype(numpy.float32)
            m = gemmi.FloatGrid(arr, cell, gemmi.SpaceGroup('P 1'))
            asu_data = gemmi.transform_map_to_f_phi(m).prepare_asu_data()
            m2 = asu_data.transform_f_phi_to_map(exact_size=size)
            self.assertEqual(m2.array.shape, tuple(size))
            compare_maps(self, m2, arr, atol=1e-5)

    @unittest.skipIf(numpy is None, 'requires NumPy')
    def test_ensure_asu_phase_wrap(self):
        mtz = gemmi.Mtz(with_base=True)
        mtz.spacegroup = gemmi.find_spacegroup_by_name('P 1')
        mtz.set_cell_for_all(gemmi.UnitCell(10, 10, 10, 90, 90, 90))
        mtz.add_column('PHI', 'P')
        mtz.set_data(numpy.array([[-1, 0, 0, 1e-6],
                                  [-2, 0, 0, 0.0],
                                  [-3, 0, 0, float('nan')]],
                                 dtype=numpy.float32))
        mtz.ensure_asu()
        phi_col = list(mtz.column_with_label('PHI'))
        self.assertEqual(phi_col[0], 0.0)
        self.assertEqual(phi_col[1], 0.0)
        self.assertEqual(math.copysign(1.0, phi_col[1]), 1.0)
        self.assertTrue(math.isnan(phi_col[2]))

if __name__ == '__main__':
    unittest.main()
