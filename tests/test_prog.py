#!/usr/bin/env python

import cmath
import math
import os
import shlex
import shutil
import sys
import subprocess
import tempfile
import unittest
try:
    import gemmi
except ImportError:
    gemmi = None

TOP_DIR = os.path.join(os.path.dirname(__file__), "..")

# The program to test: $GEMMI_PROGRAM if set, otherwise the program built
# together with the imported module (<build>/gemmi next to <build>/py/gemmi/),
# and only then the gemmi found in $PATH.
def find_gemmi():
    path = os.environ.get('GEMMI_PROGRAM')
    if path:
        return os.path.abspath(path)
    if gemmi:
        module_dir = os.path.dirname(os.path.realpath(gemmi.__file__))
        build_dir = os.path.dirname(os.path.dirname(module_dir))
        for name in ('gemmi', 'gemmi.exe'):
            path = os.path.join(build_dir, name)
            if os.path.isfile(path):
                return path
    return shutil.which('gemmi')

GEMMI_PROGRAM = find_gemmi()

# Skip tests if the program is not found,
# or its version doesn't match the library.
def has_gemmi():
    if GEMMI_PROGRAM is None:
        return False
    try:
        v = subprocess.check_output([GEMMI_PROGRAM, '--version'], cwd=TOP_DIR)
    except OSError:  # usually FileNotFoundError
        return False
    except subprocess.CalledProcessError as e:
        print('Error when running gemmi --version:\n  cmd:', e.cmd,
              '\n  output:', e.output.decode(),
              '\n  returncode:', e.returncode)
        return False
    assert v.startswith(b'gemmi 0.')
    prog_ver = v.split()[1].decode()
    if gemmi and gemmi.__version__ != prog_ver:
        print(f'NOTE: gemmi {prog_ver} ({GEMMI_PROGRAM}) mismatches',
              f'gemmi module {gemmi.__version__}. Skipping.')
        return False
    return True

@unittest.skipIf(not has_gemmi(), "Program gemmi not found.")
class TestProg(unittest.TestCase):
    def do(self, example):
        cmd, _, rest = example.partition('\n')
        assert cmd.startswith('$ gemmi ')
        args = [GEMMI_PROGRAM] + shlex.split(cmd[len('$ gemmi '):])
        output = subprocess.check_output(args, cwd=TOP_DIR,
                                         stderr=subprocess.STDOUT)
        expected_lines = rest.splitlines()
        output_lines = output.decode().splitlines()
        if expected_lines[0].startswith('[...]'):
            t = expected_lines.pop(0)
            if len(t) > 8:
                n1, n2 = t[5:].split()
                output_lines = output_lines[int(n1):int(n2)]
            else:
                output_lines = output_lines[-len(expected_lines):]
        self.assertEqual(expected_lines, output_lines)

    def test_validate_profile_file_without_profiles(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = os.path.join(tmp_dir, 'empty.cif')
            with open(path, 'w') as f:
                f.write('# no blocks\n')
            dic = os.path.join(TOP_DIR, 'tests', 'mmcif_pdbx_v50_frag.dic')
            cif_path = os.path.join(TOP_DIR, 'tests', 'misc.cif')
            r = subprocess.run([GEMMI_PROGRAM, 'validate', '-d', dic,
                                '--mandatory=' + path, cif_path],
                               cwd=TOP_DIR, capture_output=True)
        self.assertEqual(r.returncode, 1)
        self.assertIn(b'no profiles in', r.stderr)

    def test_fprime1(self):
        # example from program.rst
        self.do('''\
$ gemmi fprime --wavelength=1.2 Se
Element	 E[eV]	Wavelength[A]	   f'   	  f"
Se	10332.0	 1.2    	 -1.4186	0.72389
''')

    def test_fprime2(self):
        self.do('''\
$ gemmi fprime --energy=12345 Se
Element	 E[eV]	Wavelength[A]	   f'   	  f"
Se	12345.0	 1.00433	 -3.1985	0.52258
''')

    def test_sfcalc1(self):
        self.do('''\
$ gemmi sfcalc --compare=tests/2242624.hkl tests/2242624.cif
RMSE=0.019256  0.2252%  max|dF|=0.04785  R=0.191%  sum(F^2)_ratio=1.00094
''')

    def test_sfcalc2(self):
        self.do('''\
$ gemmi sfcalc --wavelength=0 --compare=tests/2242624.hkl tests/2242624.cif
RMSE=0.10942  1.295%  max|dF|=0.1498  R=1.279%  sum(F^2)_ratio=1.01019
''')

    def test_sfcalc3(self):
        self.do('''\
$ gemmi sfcalc --ciffp --compare=tests/2242624.hkl tests/2242624.cif
RMSE=0.019724  0.2307%  max|dF|=0.04863  R=0.196%  sum(F^2)_ratio=1.00101
''')

    def test_sfcalc4(self):
        self.do('''\
$ gemmi sfcalc -w0 --hkl=4,9,0 --hkl=5,6,4 --hkl=1,1,1 tests/2013551.cif
 (4 9 0)	1.12314664	180.000000
 (5 6 4)	1.49089617	180.000000
 (1 1 1)	11.22159039	0.000000
''')

    @unittest.skipIf(sys.platform == 'win32', 'with MSVC it differs slightly')
    def test_sfcalc_5wkd(self):
        self.do('''\
$ gemmi sfcalc --blur=12 --dmin=2.5 --rate=2.5 --rcut=1e-7 --test tests/5wkd.pdb
[...] 65 81
 (-3 1 5)	  52.06	  52.061 	 92.51	 92.510	d= 2.51
 (-2 0 1)	 150.22	 150.220 	  0.00	  0.000	d=13.74
 (-2 0 2)	  28.77	  28.772 	180.00	180.000	d= 7.34
 (-2 0 3)	  59.57	  59.567 	  0.00	  0.000	d= 4.92
 (-2 0 4)	   0.67	   0.673 	180.00	180.000	d= 3.68
 (-2 0 5)	  37.84	  37.841 	  0.00	  0.000	d= 2.94
 (-1 1 1)	 129.99	 129.995 	  9.32	  9.325	d= 4.54
 (-1 1 2)	  24.47	  24.467 	 57.48	 57.476	d= 4.01
 (-1 1 3)	  25.80	  25.804 	170.83	170.828	d= 3.42
 (-1 1 4)	  26.26	  26.259 	 12.01	 12.014	d= 2.90
 (0 0 1)	 148.94	 148.939 	  0.00	  0.000	d=14.44
 (0 0 2)	 228.09	 228.088 	180.00	180.000	d= 7.22
 (0 0 3)	 101.65	 101.648 	180.00	180.000	d= 4.81
 (0 0 4)	 319.37	 319.372 	  0.00	  0.000	d= 3.61
 (0 0 5)	 235.60	 235.597 	  0.00	  0.000	d= 2.89
 (1 1 0)	  43.04	  43.044 	166.27	166.275	d= 4.75
''')  # noqa: E501
#RMSE=5.7890e-05  8.194e-05%  max|dF|=0.0001430  R=0.000%  <dPhi>=1.158e-05

    @unittest.skipIf(sys.platform == 'win32', 'with MSVC it differs slightly')
    def test_sfcalc_1pfe(self):
        self.do('''\
$ gemmi sfcalc --dmin=9 --rate=4 --blur=70 --rcut=1e-7 --test -v tests/1pfe.cif.gz
[...] 41 51
 (2 1 5)	 251.29	 251.287 	214.22	214.220	d=10.02
 (2 1 6)	 300.96	 300.961 	 41.99	 41.989	d= 9.25
 (2 2 0)	 349.07	 349.072 	180.00	180.000	d= 9.84
 (2 2 1)	 202.08	 202.077 	270.00	270.000	d= 9.77
 (2 2 2)	 471.47	 471.469 	  0.00	  0.000	d= 9.56
 (2 2 3)	 913.55	 913.547 	 90.00	 90.000	d= 9.23
 (3 0 0)	 591.82	 591.825 	180.00	180.000	d=11.37
 (3 0 1)	 460.96	 460.959 	180.00	180.000	d=11.25
 (3 0 2)	 506.71	 506.712 	180.00	180.000	d=10.93
 (3 0 3)	 137.15	 137.152 	180.00	180.000	d=10.45
''')  # noqa: E501
#RMSE=0.00054812  8.627e-05%  max|dF|=0.002943  R=0.000%  <dPhi>=3.569e-06

    # example from program.rst
    def test_align_text(self):
        self.do('''\
$ gemmi align -p --match=0 --gapo=0 --text-align Saturday Sunday
Score: -3   CIGAR: 1M2I5M
Saturday
|  |.|||
S--unday
''')

    def test_mtz2cif_5e5z(self):
        self.do('''\
$ gemmi mtz2cif tests/5e5z.mtz -
[...] -158 -155
1 2 0 o 46.859 0.6285 68.443 0.4591
1 2 1 x ? ? ? ?
1 2 2 f 38.249 0.3855 61.841 0.3117
''')

    def test_cif2mtz_dir_block_name(self):
        # the block name must not make cif2mtz --dir write elsewhere
        with open(os.path.join(TOP_DIR, 'tests', '4aap-sf-subset.cif')) as f:
            text = f.read()
        self.assertEqual(text.count('\ndata_'), 1)
        with tempfile.TemporaryDirectory() as tmp_dir:
            out_dir = os.path.join(tmp_dir, 'a', 'b')
            os.makedirs(out_dir)
            cif_path = os.path.join(tmp_dir, 'in.cif')
            with open(cif_path, 'w') as f:
                f.write(text.replace('\ndata_r4aapsf\n', '\ndata_../../x:y\n'))
            subprocess.check_output([GEMMI_PROGRAM, 'cif2mtz',
                                     '--dir=' + out_dir, cif_path],
                                    stderr=subprocess.STDOUT)
            self.assertEqual(os.listdir(out_dir), ['.._.._x_y.mtz'])
            self.assertFalse(os.path.exists(os.path.join(tmp_dir, 'x:y.mtz')))

    def test_contacts_4oz7(self):
        self.do('''\
$ gemmi contact --maxdist=2.5 --ignore=4 tests/4oz7.pdb
metalc5      N   22Q A   1                CU   CU1 B 101     1555   6345  2.05
metalc6      S   22Q A   1                CU   CU1 B 101     1555   6345  2.26
metalc7      N   22Q B   1                CU   CU1 A 101     1555   6344  2.07
metalc8      S   22Q B   1                CU   CU1 A 101     1555   6344  2.22
''')

    def test_set_long_number(self):
        # a coordinate that does not fit in the output field is an error
        # (before: bytes after the 16-byte buffer were written to the output)
        cif = """data_x
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_asym_id
_atom_site.pdbx_PDB_model_num
ATOM 1 C CA ALA A 1 %s 2.0 3.0 1.0 20.0 A 1
"""
        with tempfile.TemporaryDirectory() as tmp_dir:
            inp = os.path.join(tmp_dir, 'in.cif')
            out = os.path.join(tmp_dir, 'out.cif')
            with open(inp, 'w') as f:
                f.write(cif % '1.0')
            subprocess.check_call([GEMMI_PROGRAM, 'set', '--shift=1 0 0',
                                   inp, out])
            with open(out) as f:
                self.assertIn('ATOM 1 C CA ALA A 1 2.000 2.000 3.000', f.read())
            with open(inp, 'w') as f:
                f.write(cif % '1e20')
            with self.assertRaises(subprocess.CalledProcessError):
                subprocess.check_output([GEMMI_PROGRAM, 'set', '--shift=1 0 0',
                                         inp, out], stderr=subprocess.STDOUT)

    @unittest.skipIf(gemmi is None, "gemmi module not found.")
    def test_map2sf_base_negative_l(self):
        # With --base, F and phi are calculated for the reflections of
        # the base file. In P 31 the reciprocal ASU includes l < 0.
        grid = gemmi.FloatGrid(16, 16, 24)
        grid.set_unit_cell(gemmi.UnitCell(30, 30, 40, 90, 90, 120))
        grid.spacegroup = gemmi.SpaceGroup('P 31')
        for p in grid:
            p.value = math.sin(0.3 * p.u + 0.7 * p.v * p.v + 1.1 * p.w)
        ccp4 = gemmi.Ccp4Map()
        ccp4.grid = grid
        ccp4.update_ccp4_header()
        with tempfile.TemporaryDirectory() as tmp_dir:
            map_path = os.path.join(tmp_dir, 'in.ccp4')
            ref_path = os.path.join(tmp_dir, 'ref.mtz')
            out_path = os.path.join(tmp_dir, 'out.mtz')
            ccp4.write_ccp4_map(map_path)
            # without --base: reflections of the ASU
            subprocess.check_output([GEMMI_PROGRAM, 'map2sf', map_path,
                                     ref_path, 'F', 'PHI'],
                                    stderr=subprocess.STDOUT)
            subprocess.check_output([GEMMI_PROGRAM, 'map2sf',
                                     '--base=' + ref_path, map_path,
                                     out_path, 'FB', 'PHIB'],
                                    stderr=subprocess.STDOUT)
            mtz = gemmi.read_mtz_file(out_path)
        columns = [mtz.column_with_label(label)
                   for label in ('L', 'F', 'PHI', 'FB', 'PHIB')]
        n_negative_l = 0
        for l_index, f, phi, fb, phib in zip(*columns):
            if l_index < 0:
                n_negative_l += 1
            z = cmath.rect(f, math.radians(phi))
            zb = cmath.rect(fb, math.radians(phib))
            self.assertLess(abs(z - zb), 1e-4 * max(1., abs(z)))
        self.assertGreater(n_negative_l, 0)

if __name__ == '__main__':
    unittest.main()
