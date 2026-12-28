#!/usr/bin/env python

import gc
import gzip
import os
import pickle
import unittest
from gemmi import cif
from common import get_path_for_tempfile

class TestDoc(unittest.TestCase):
    def test_slicing_and_pickling(self):
        doc = cif.read_string("""
            data_a
            _one 1 _two 2 _three 3
            data_b
            _four 4
            data_c
            _two 2 _four 4 _six 6
        """)
        self.assertTrue('a' in doc)
        self.assertFalse('d' in doc)
        self.assertEqual([b.name for b in doc[:1]], ['a'])
        self.assertEqual([b.name for b in doc[1:]], ['b', 'c'])
        self.assertEqual([b.name for b in doc[:]], ['a', 'b', 'c'])
        self.assertEqual([b.name for b in doc[1:-1]], ['b'])
        self.assertEqual([b.name for b in doc[1:1]], [])

        unpickled = pickle.loads(pickle.dumps(doc))
        self.assertEqual(unpickled.as_string(), doc.as_string())

class TestBlock(unittest.TestCase):
    def test_find(self):
        block = cif.read_string(b"""
            data_test
            _one 1 _two 2 _three 3
            _nonloop_a alpha
            _nonloop_b beta
            loop_ _la _lb _ln A B 1 C D 2
        """).sole_block()
        gc.collect()
        values = block.find_values('_la')
        self.assertEqual(list(values), ['A', 'C'])

        rows = list(block.find(['_lb', '_la']))  # changed order
        gc.collect()
        self.assertEqual(list(rows[0]), ['B', 'A'])
        self.assertEqual(rows[1][1], 'C')

        self.assertEqual(block.get_index('_nonloop_b'), 4)
        self.assertIsNone(block[4].loop)
        self.assertEqual(block[4].pair[0], '_nonloop_b')
        self.assertEqual(block.get_index('_lb'), 5)
        self.assertEqual(block[5].loop.tags[1], '_lb')
        self.assertIsNone(block[5].pair)

        rows = list(block.find('_nonloop_', ['a', 'b']))
        gc.collect()
        self.assertEqual([list(r) for r in rows], [['alpha', 'beta']])

        tab = block.find('_l', ['a', 'n'])
        self.assertEqual(tab.find_row('A')[1], '1')
        self.assertRaises(RuntimeError, tab.find_row, 'B')
        self.assertEqual(tab.find_row('C')[1], '2')
        self.assertEqual(tab.column(0)[1], 'C')
        self.assertEqual(tab.column(1)[0], '1')
        self.assertEqual(tab.find_column('a')[1], 'C')
        self.assertEqual(tab.find_column('_ln')[0], '1')

        tab = block.find(['_lb', '_ln'])
        self.assertRaises(RuntimeError, tab.find_row, 'A')
        self.assertEqual(tab.find_row('B')[1], '1')
        self.assertEqual(tab.find_row('D')[1], '2')

        tab = block.find(['_la', '?_nop', '?_ln'])
        self.assertEqual(len(tab), 2)
        self.assertEqual(tab.width(), 3)
        row = tab[0]
        self.assertIsNotNone(row.get(0))
        self.assertEqual(row[0], 'A')
        self.assertIsNone(row.get(1))
        self.assertEqual(row[2], '1')
        self.assertTrue("None" in repr(row))

    def test_find_values(self):
        v1 = cif.read_string('data_a _v1 one')[0].find_values('_v1')
        gc.collect()
        self.assertListEqual(list(v1), ['one'])
        v2 = cif.read_string('data_a loop_ _v2 a b')[0].find_values('_v2')
        gc.collect()
        self.assertListEqual(list(v2), ['a', 'b'])

    def test_set_pair(self):
        doc = cif.read_string('data_a _a 1 _b 2 _c 3')
        block = doc[0]
        block.set_pair('_d', '9')
        block.set_pair('_b', '8')
        self.assertEqual(block.find_pair('_a'), ('_a', '1'))
        self.assertEqual(block.find_value('_b'), '8')
        self.assertEqual(block.find_value('_c'), '3')
        self.assertEqual(block.find_value('_d'), '9')

    def test_set_pairs(self):
        doc = cif.read_string('data_a _zza 0 _z_a 1 _Z_b 2 _z_C 3 _zzb 4')
        block = doc[0]
        expected = [('_zza', '0'), ('_z_a', '1'), ('_Z_b', '2'),
                    ('_z_C', '3'), ('_zzb', '4')]
        self.assertEqual([v.pair for v in block], expected)
        block.set_pairs('_z_', {'1': 5})
        expected.insert(4, ('_z_1', '5'))
        self.assertEqual([v.pair for v in block], expected)
        block.set_pairs('_z_', {'B': 10, 'c' : 11, 'a': 9})
        expected[1:4] = [('_z_a', '9'), ('_z_B', '10'), ('_z_c', '11')]
        self.assertEqual([v.pair for v in block], expected)

    def test_set_loop(self):
        block = cif.read_string('data_a _c.a 1 _c.b 2 _c.c 3 loop_ _cx.b 3')[0]
        block.init_loop('_cx.', ['b']).add_row(['x'])
        self.assertEqual(block.find_value('_c.a'), '1')
        block.init_mmcif_loop('_c.', ['c']).add_row(['y'])
        self.assertEqual(block.find_value('_c.a'), None)
        loop = block.init_loop('_c.', ['c', 'd'])
        loop.set_all_values([list('one'), list('two')])
        self.assertEqual(loop.width(), 2)
        self.assertEqual(loop.length(), 3)
        self.assertEqual(list(block.find(['_c.c', '_c.d'])[1]), ['n', 'w'])
        tab = block.find_or_add('_c.', ['d'])
        self.assertEqual((tab.width(), len(tab)), (1, 3))
        tab = block.find_or_add('_c.', ['d', 'c'])
        self.assertEqual((tab.width(), len(tab)), (2, 3))
        tab = block.find_or_add('_u.', ['d', 'c'])
        self.assertEqual((tab.width(), len(tab)), (2, 0))

    def test_erase(self):
        block = cif.read_string('data_a _a_a 1 _a_b 2 _a_c 3 loop_ _x 4')[0]
        block.find('_a_', ['a', '?x', '?c', '?bb']).erase()
        self.assertEqual(block.as_string().split(),
                         ['data_a', '_a_b', '2', 'loop_', '_x', '4'])

    def test_setitem(self):
        block = cif.read_string('data_a _a 1 _b 2 _c 3')[0]
        self.assertEqual(block.find_value('_b'), '2')
        col_b = block.find_values('_b')
        col_b[0] = '20'
        self.assertEqual(block.find_value('_b'), '20')
        bc = block.find(['_b', '_a'])
        self.assertEqual(bc[0]['_a'], '1')
        bc[0][0] = '30'
        self.assertEqual(block.find_value('_b'), '30')
        bc[0][1] = '40'
        self.assertEqual(block.find_value('_a'), '40')
        self.assertEqual(bc[0]['_a'], '40')
        bc[0]['_a'] = '44'
        self.assertEqual(block.find_value('_a'), '44')
        self.assertEqual(block.find_value('_a'), '44')
        self.assertEqual(block.find_value('_b'), '30')

    def test_add_row(self):
        block = cif.read_string('data_a loop_ _x _y 1 2 3 4')[0]
        loop = block.find_loop('_x').get_loop()
        loop.add_row(['5', '6'])
        self.assertEqual(loop.values, ['1', '2', '3', '4', '5', '6'])
        loop.add_row(['?', '0'], 0)
        self.assertEqual(list(block.find_values('_y')), '0 2 4 6'.split())
        self.assertEqual(loop.length(), 4)
        block.find(['_x']).append_row(['xa'])
        block.find(['_y']).append_row(['ya'])
        block.find(['_y', '_x']).append_row(['yb', 'xb'])
        loop.add_columns(column_names=['_a', '_z'], value='A')
        loop.remove_column('_a')
        self.assertEqual(loop.tags, ['_x', '_y', '_z'])
        block.find(['_x', '_y']).append_row(['xc', 'yc'])
        self.assertEqual(loop.length(), 8)
        self.assertEqual(list(block.find_values('_x')),
                         '? 1 3 5 xa . xb xc'.split())
        self.assertEqual(list(block.find_values('_y')),
                         '0 2 4 6 . ya yb yc'.split())
        self.assertEqual(list(block.find_values('_z')),
                         'A A A A A A A .'.split())

    def test_set_mmcif_category(self):
        doc = cif.Document()
        block = doc.add_new_block('b')
        block.set_mmcif_category('_c', {
            'one': ['?', 'ab', ';text field\n;'],
            'two': [-1, 4./3, '"double quoted"']}, raw=True)
        self.assertEqual(block.find_values('_c.one')[0], '?')
        self.assertEqual(block.find_values('_c.one').str(1), 'ab')
        self.assertEqual(block.find_values('_c.one').str(2), 'text field')
        self.assertEqual(block.find_values('_c.two').str(0), '-1')
        self.assertEqual(block.find_values('_c.two').str(2), 'double quoted')
        block.set_mmcif_category('_d', {
            'one': [None, 'a b', 'text\nfield'],
            'two': [-1, '?', False]})
        def check_d():
            self.assertEqual(block.find_values('_d.one')[0], '?')
            self.assertEqual(block.find_values('_d.one').str(1), 'a b')
            self.assertEqual(block.find_values('_d.one').str(2), 'text\nfield')
            self.assertEqual(block.find_values('_d.one')[2], ';text\nfield\n;')
            self.assertEqual(block.find_values('_d.two').str(0), '-1')
            self.assertEqual(block.find_values('_d.two').str(1), '?')
            self.assertEqual(block.find_values('_d.two')[2], '.')
        check_d()
        block.set_mmcif_category('_D', {
            'one': ['?', "'a b'", ';text\nfield\n;'],
            'two': ['-1', "'?'", '.']},
            raw=True)
        self.assertEqual(set(block.find_mmcif_category('_d').tags),
                         {'_D.one', '_D.two'})
        check_d()
        block.set_mmcif_category('_d', {
            'one': [None, "'a b'", ';text\nfield\n;'],
            'two': [-1, "'?'", False]},
            raw=True)
        check_d()
        block.set_mmcif_category('_d', block.get_mmcif_category('_D'))
        check_d()
        block.set_mmcif_category('_d', block.get_mmcif_category('_d', raw=True),
                                 raw=True)
        check_d()
        block.set_mmcif_category('_d', {})
        self.assertEqual(block.find_mmcif_category('_d').width(), 0)

    def test_mmcif_file(self):
        path = os.path.join(os.path.dirname(__file__), '5i55.cif')
        block = cif.read(path).sole_block()
        categories = block.get_mmcif_category_names()
        self.assertEqual(len(categories), 60)
        self.assertIn('_chem_comp_atom.', categories)
        self.assertIn('_chem_comp_bond.', categories)
        entry_cat = block.get_mmcif_category('_entry')
        self.assertEqual(entry_cat, {'id': ['5I55']})
        drw_cat = block.get_mmcif_category('_diffrn_radiation_wavelength.')
        self.assertEqual(drw_cat, {'id': ['1', '2', '3'],
                                   'wavelength': ['0.9792', '0.9794', '0.9796'],
                                   'wt': ['1.0']*3})
        cc_cat = block.get_mmcif_category('_chem_comp.')
        self.assertEqual(cc_cat['mon_nstd_flag'][:2], [False, 'y'])
        self.assertEqual(cc_cat['pdbx_synonyms'][:2], [None, None])

        # test __delitem__
        del block.find(['_entry.id'])[0]
        entry_cat = block.get_mmcif_category('_entry')
        self.assertEqual(entry_cat, {'id': []})
        def nums():
            return list(block.find_values('_entity_poly_seq.num'))
        tab = block.find(['_entity_poly_seq.mon_id'])
        self.assertEqual(nums(), [str(i) for i in range(1, 23)])
        del tab[1::2]
        self.assertEqual(nums(), [str(i) for i in range(1, 23, 2)])
        del tab[3:]
        self.assertEqual(nums(), ['1', '3', '5'])
        del tab[:-1]
        self.assertEqual(nums(), ['5'])

    def test_reading_small_gzipped_files(self):
        # for small files the size is taken from the gzip trailer (ISIZE)
        content = gzip.compress(b'data_x _a.b 1\n')
        path = get_path_for_tempfile(suffix='.cif.gz')
        try:
            # corrupted file: ISIZE changed to 0
            with open(path, 'wb') as f:
                f.write(content[:-4] + bytes(4))
            with self.assertRaises(RuntimeError):
                cif.read(path)
            # corrupted CRC (the error comes after all data was read)
            with open(path, 'wb') as f:
                f.write(content[:-8] + bytes(4) + content[-4:])
            with self.assertRaises(RuntimeError):
                cif.read(path)
            # two gzip members, the last one empty (ISIZE of the file is 0)
            with open(path, 'wb') as f:
                f.write(content + gzip.compress(b''))
            block = cif.read(path).sole_block()
            self.assertEqual(block.find_value('_a.b'), '1')
        finally:
            os.remove(path)

    def test_reading_gzipped_file(self):
        path = os.path.join(os.path.dirname(__file__), '1pfe.cif.gz')
        cif_doc = cif.read(path)
        block = cif_doc.sole_block()
        categories = block.get_mmcif_category_names()
        self.assertEqual(categories[0], '_entry.')
        self.assertEqual(len(categories), 72)
        exptl = block.find_mmcif_category('_exptl')
        self.assertEqual(exptl.get_prefix(), '_exptl.')
        self.assertEqual(list(exptl.tags), ['_exptl.entry_id', '_exptl.method',
                                            '_exptl.crystals_number'])
        self.assertEqual(len(exptl), 1)
        self.assertEqual(exptl.width(), 3)
        exptl = block.find_mmcif_category('_exptl')
        self.assertEqual(len(exptl), 1)
        self.assertEqual(exptl.width(), 3)
        self.assertEqual(exptl[0].str(1), 'X-RAY DIFFRACTION')
        struct_asym = block.find_mmcif_category('_struct_asym')
        self.assertEqual(len(struct_asym), 7)
        self.assertEqual(struct_asym.width(), 5)
        self.assertListEqual(list(struct_asym[3]), ['D', 'N', 'N', '4', '?'])
        nonexistent = block.find_mmcif_category('_nonexistent')
        self.assertRaises(RuntimeError, nonexistent.get_prefix)
        self.assertEqual(len(nonexistent), 0)
        self.assertEqual(nonexistent.width(), 0)

    def test_file_not_found(self):
        with self.assertRaises(IOError):
            cif.read('file-that-does-not-exist.cif')

    def test_syntax_error(self):
        with self.assertRaises(ValueError):
            cif.read_string('data_a boom')

    def test_line_endings(self):
        lines = ['data_a', '_a_field', ';', 'text line', '2nd line', ';']
        for eol in ('\r\n', '\n'):
            input_str = eol.join(lines) + eol
            doc = cif.read_string(input_str)
            output_str = doc.as_string()
            self.assertEqual(input_str.replace(eol, '\n'), output_str)

    def test_text_field_eol(self):
        # use fragment of ma-bak-cepc-0017.cif
        path = os.path.join(os.path.dirname(__file__), 'eol-test.cif')
        with open(path) as f:
            cif_string = f.read()
        doc = cif.read_string(cif_string)
        output = doc.as_string()
        self.assertEqual([s.rstrip() for s in cif_string.splitlines()],
                         output.splitlines())

    def test_write_style(self):
        doc = cif.read_string('data_one _x y')
        self.assertEqual(doc.as_string(), doc[0].as_string())
        self.assertEqual(doc.as_string().splitlines(), ['data_one', '_x y'])
        options = cif.WriteOptions()
        options.align_pairs = 33
        self.assertEqual(doc.as_string(options).splitlines(),
                         ['data_one', '_x                                y'])

    def test_write_wide_alignment(self):
        # padding wider than the 4 KiB write buffer used to overflow it
        long_value = 'v' * 5000
        doc = cif.read_string('data_a _x 1 loop_ _y.a _y.b %s 2 3 4' % long_value)
        options = cif.WriteOptions()
        options.align_pairs = 5000
        options.align_loops = 5000
        output = doc.as_string(options)
        lines = output.splitlines()
        self.assertEqual(lines[1], '_x' + ' ' * 4999 + '1')
        self.assertEqual(lines[-2], long_value + ' 2')
        self.assertEqual(lines[-1], '3' + ' ' * 5000 + '4')
        block = cif.read_string(output)[0]
        self.assertEqual(block.find_value('_x'), '1')
        self.assertEqual(list(block.find_loop('_y.a')), [long_value, '3'])

    def test_relion_syntax_exception(self):
        block = cif.read_string("""\
            data_
            loop_
            _rlnImageName
            _rlnMicrographName
            _rlnDefocusU
            _rlnDefocusV
            mic1/img000001.spi mic1 10000 10500
            mic1/img000002.spi mic1 10000 10501
            """).sole_block()
        self.assertEqual(block.name, ' ')
        item = block[0]
        self.assertEqual(item.line_number, 2)
        table = block.item_as_table(item)
        self.assertEqual(table[1][3], '10501')

    def test_case_sensitivity(self):
        block = cif.read_string("""
            daTA_test
            _One 1 _two 2 _thrEE 3
            _NonLoop_a alpha
            _nonloop_B beta
            loop_ _laAa _lbBb _ln A B 1 C D 2
        """).sole_block()
        values = block.find_values('_laaA')
        self.assertEqual(list(values), ['A', 'C'])

        rows = list(block.find(['_lBbb', '_lAaa']))  # changed order
        self.assertEqual(list(rows[0]), ['B', 'A'])

        self.assertEqual(block.get_index('_nonlOOp_b'), 4)
        self.assertEqual(block.get_index('_lBBB'), 5)
        self.assertEqual(block.find_pair('_Three'), ('_thrEE', '3'))

        values.erase()
        block.find_values('_two').erase()
        block.find_values('_nonloop_b').erase()
        expected = """\
            data_test
            _One 1 _thrEE 3
            _NonLoop_a alpha
            loop_ _lbBb _ln  B 1  D 2"""
        block_str = block.as_string()
        self.assertEqual(block_str.split(), expected.split())

        unpickled = pickle.loads(pickle.dumps(block))
        self.assertEqual(unpickled.as_string(), block_str)

class TestQuote(unittest.TestCase):
    def test_quote(self):
        self.assertEqual(cif.quote('a.b-c'), 'a.b-c')
        self.assertEqual(cif.quote('loop_'), "'loop_'")
        self.assertEqual(cif.quote('a"\nb'), ';a"\nb\n;')
        self.assertEqual(cif.quote(u'\u0394'), u"'\u0394'")

def full_path(filename):
    return os.path.join(os.path.dirname(__file__), filename)

class TestDictionary(unittest.TestCase):
    def test_frame_reading(self):
        block = cif.read(full_path('mmcif_pdbx_v50_frag.dic')).sole_block()
        self.assertIsNone(block.find_frame('heyho'))
        frame = block.find_frame('_atom_site.auth_atom_id')
        code = frame.find_value('_item_type.code')
        self.assertEqual(code, 'atcode')

    def test_validation(self):
        doc = cif.read_string("""
            data_dummy_block
            loop_
            _atom_site.auth_asym_id
            _atom_site.auth_comp_id
            _atom_site.auth_atom_id
            A CYS N
            A CYS CA
            _custom_tag 5
            loop_ _another_one 6
        """)
        msg_list = []
        ddl = cif.Ddl(logger=(lambda msg: msg_list.append(msg), 6))
        ddl.read_ddl(cif.read(full_path('mmcif_pdbx_v50_frag.dic')))
        self.assertEqual(msg_list, [])
        self.assertFalse(ddl.validate_cif(doc))
        self.assertEqual(msg_list,
                         ['[dummy_block] unknown tag _custom_tag',
                          '[dummy_block] unknown tag _another_one',
                          '[dummy_block] missing mandatory tag: _atom_site.id',
                          '[dummy_block] missing category key: _atom_site.id'])
        # without the mandatory-item check, unknown tags alone don't fail
        ddl_nm = cif.Ddl(logger=(None, 0), use_mandatory=False)
        ddl_nm.read_ddl(cif.read(full_path('mmcif_pdbx_v50_frag.dic')))
        self.assertTrue(ddl_nm.validate_cif(doc))

        # try out set_logger()
        counter = 0
        def incr_counter(_):
            nonlocal counter
            counter += 1
        ddl.set_logger((incr_counter, 7))
        ddl.validate_cif(doc)
        self.assertEqual(counter, len(msg_list))

        msg_list = []
        ddl.set_logger(lambda msg: msg_list.append(msg))
        doc = cif.read_string("""
            data_b2
            _something.unexpected here
            loop_
            _atom_site.id
            _atom_site.auth_asym_id
            _atom_site.auth_comp_id
            _atom_site.auth_atom_id
            _atom_site.attached_hydrogens
            1 A CYS N   -1
            2 'hey hey' CYS CA   1
            2 A CYS CA   1

            _exptl_crystal.id 1
            _exptl_crystal.density_percent_sol   10.5
        """)
        ddl.validate_cif(doc)
        expected = [
            '[b2] unknown tag _something.unexpected',                 # 1
            "string:4 [b2] _atom_site.auth_asym_id: "
            "'hey hey' does not match the code regex",                # 2
            'string:4 [b2] _atom_site.attached_hydrogens: '
            'value out of expected range: -1',                        # 3
            '[b2] category atom_site has 1 duplicated key:\n  id=2',  # 4
        ]
        self.assertEqual(msg_list, expected)
        msg_list = []
        ddl.use_deposition_checks = True
        ddl.validate_cif(doc)
        expected.insert(-1, 'string:15 [b2] value out of expected range: 10.5')
        self.assertEqual(msg_list, expected)

    def test_validation_issues(self):
        dic = full_path('mmcif_pdbx_v50_frag.dic')
        ddl = cif.Ddl(logger=(None, 0))
        ddl.read_ddl(cif.read(dic))
        doc = cif.read_string("""
            data_b3
            _custom_tag 5
            loop_
            _atom_site.id
            _atom_site.auth_asym_id
            _atom_site.attached_hydrogens
            1 A 1
            2 'hey hey' -1
            2 A -2
            2 B 1
        """)
        issues = ddl.find_issues(doc)
        Kind = cif.DdlIssue.Kind
        self.assertEqual([(i.kind, i.is_error, i.tag, i.line, i.count) for i in issues],
                         [(Kind.UnknownTag, False, '_custom_tag', -1, 1),
                          (Kind.BadValue, True, '_atom_site.auth_asym_id', 4, 1),
                          (Kind.BadValue, True, '_atom_site.attached_hydrogens', 4, 2),
                          (Kind.DuplicatedKey, False, '_atom_site.id', -1, 2)])
        self.assertEqual(issues[0].block, 'b3')
        self.assertEqual(issues[0].examples, [])
        self.assertEqual([(e.row, e.text) for e in issues[1].examples],
                         [(1, 'hey hey')])
        self.assertEqual([(e.row, e.text) for e in issues[2].examples],
                         [(1, '-1'), (2, '-2')])
        self.assertEqual(issues[2].message, '_atom_site.attached_hydrogens: '
                                            'value out of expected range: -1')
        self.assertEqual([(e.row, e.text) for e in issues[3].examples],
                         [(2, 'id=2'), (3, 'id=2')])
        self.assertEqual(issues[3].message, 'category atom_site has 2 duplicated keys,'
                                            ' first one:\n  id=2')
        self.assertFalse(ddl.validate_cif(doc))
        # issues in save frames are reported, but do not fail validation
        doc_frame = cif.read_string('data_d\nsave_f\n'
                                    '_atom_site.attached_hydrogens -1\nsave_\n')
        frame_issues = ddl.find_issues(doc_frame)
        self.assertEqual({(i.kind, i.is_error, i.block) for i in frame_issues},
                         {(Kind.BadValue, False, 'f'),
                          (Kind.MissingItem, False, 'f'),
                          (Kind.MissingKey, False, 'f')})
        self.assertTrue(ddl.validate_cif(doc_frame))
        # max_per_item limits the stored examples, not the count
        ddl.max_per_item = 1
        issues = ddl.find_issues(doc)
        self.assertEqual([(issues[3].count, len(issues[3].examples))], [(2, 1)])
        ddl.max_per_item = 10

        # 12 invalid values of one item: one issue with count 12;
        # max_per_item limits the logged values and the examples
        rows = ''.join('%d A -1\n' % n for n in range(1, 13))
        doc = cif.read_string('data_b4\nloop_\n_atom_site.id\n'
                              '_atom_site.auth_asym_id\n'
                              '_atom_site.attached_hydrogens\n' + rows)
        for max_per_item, n_logged, n_examples in [(10, 11, 10), (0, 12, 12),
                                                   (1, 2, 1)]:
            msg_list = []
            ddl.set_logger(lambda msg: msg_list.append(msg))
            ddl.max_per_item = max_per_item
            issues = ddl.find_issues(doc)
            self.assertEqual([(i.kind, i.count) for i in issues], [(Kind.BadValue, 12)])
            self.assertEqual(len(issues[0].examples), n_examples)
            self.assertEqual(len(msg_list), n_logged)
        self.assertEqual(msg_list, [
            'string:2 [b4] _atom_site.attached_hydrogens: '
            'value out of expected range: -1',
            'string:2 [b4] _atom_site.attached_hydrogens: ... and 11 more'])

    def test_validation_enumeration_list_only_once(self):
        ddl = cif.Ddl(logger=(None, 0))
        ddl.read_ddl(cif.read_string("""
            data_pet_species
              _name '_pet_species'
              _type char
              loop_ _enumeration  parrot cat dog
            data_pet_id
              _name '_pet_id'
              _type numb
        """))
        doc = cif.read_string('data_pets\nloop_ _pet_id _pet_species\n'
                              '1 hippo\n2 cat\n3 snake\n')
        msg_list = []
        ddl.set_logger(lambda msg: msg_list.append(msg))
        issues = ddl.find_issues(doc)
        self.assertEqual(msg_list, [
            'string:2 [pets] _pet_species: hippo is not one of the allowed values:'
            '\n  parrot\n  cat\n  dog',
            'string:2 [pets] _pet_species: snake is not one of the allowed values'
            ' (see above)'])
        self.assertEqual(len(issues), 1)
        self.assertEqual(issues[0].count, 2)
        self.assertEqual(issues[0].message,
                         '_pet_species: hippo is not one of the allowed values:'
                         '\n  parrot\n  cat\n  dog')
        self.assertEqual([(e.row, e.text) for e in issues[0].examples],
                         [(0, 'hippo'), (2, 'snake')])

    def test_validation_issues_missing_parent(self):
        def find_issues(dic, text, max_per_item):
            ddl = cif.Ddl(logger=(None, 0), print_unknown_tags=False,
                          use_regex=False, use_mandatory=False,
                          use_unique_keys=False, use_linked_groups=True)
            ddl.read_ddl(cif.read_string(dic))
            ddl.max_per_item = max_per_item
            issues = ddl.find_issues(cif.read_string(text))
            return sorted((i.kind, i.is_error, i.tag, i.count,
                           [(e.row, e.text) for e in i.examples])
                          for i in issues)
        Kind = cif.DdlIssue.Kind
        # _item_linked: nulls are skipped, a single value has row -1
        item_linked = '''data_test
            save__c.id
            _item.name '_c.id'
            loop_
            _item_linked.child_name
            _item_linked.parent_name
            '_c.id'   '_p.id'
            '_e.code' '_q.code'
            save_'''
        text = 'data_b loop_ _p.id 1 2 loop_ _c.id 1 3 ? 4 3 _q.code y _e.code x'
        self.assertEqual(find_issues(item_linked, text, 10),
                         [(Kind.MissingParent, False, '_c.id', 3,
                           [(1, '3'), (3, '4'), (4, '3')]),
                          (Kind.MissingParent, False, '_e.code', 1, [(-1, 'x')])])
        self.assertEqual(find_issues(item_linked, text, 1),
                         [(Kind.MissingParent, False, '_c.id', 3, [(1, '3')]),
                          (Kind.MissingParent, False, '_e.code', 1, [(-1, 'x')])])
        # _pdbx_item_linked_group_list
        linked_group = '''data_test
            loop_
            _pdbx_item_linked_group_list.child_category_id
            _pdbx_item_linked_group_list.link_group_id
            _pdbx_item_linked_group_list.child_name
            _pdbx_item_linked_group_list.parent_name
            c 1 '_c.a' '_p.a'
            c 1 '_c.b' '_p.b' '''
        text = '''data_b loop_ _p.a _p.b 1 x 2 y
                  loop_ _c.a _c.b 1 x 1 y 2 y ? ? 3 z'''
        self.assertEqual(find_issues(linked_group, text, 10),
                         [(Kind.MissingParent, False, '_c.a', 2,
                           [(1, '1+y'), (4, '3+z')])])
        self.assertEqual(find_issues(linked_group, text, 1),
                         [(Kind.MissingParent, False, '_c.a', 2, [(1, '1+y')])])

    def test_validation_category_without_key(self):
        dic = cif.read_string("""data_test
            save_x
            _category.id x
            _category.mandatory_code no
            save_
            save__x.a
            _item.name '_x.a'
            _item.category_id x
            _item.mandatory_code no
            save_""")
        ddl = cif.Ddl(logger=(None, 0), print_unknown_tags=False,
                      use_regex=False, use_mandatory=False)
        ddl.read_ddl(dic)
        # without _category_key.name every row has the same (empty) key,
        # as in earlier versions
        issues = ddl.find_issues(cif.read_string('data_b loop_ _x.a 1 1 2'))
        self.assertEqual([(i.kind, i.tag, i.count) for i in issues],
                         [(cif.DdlIssue.Kind.DuplicatedKey, '_x.a', 2)])

    # a minimal DDL2 dictionary with _item.mandatory_code and
    # _pdbx_item.mandatory_code (also without _pdbx_item.name, as in v50)
    PROFILE_TEST_DIC = """\
data_test.dic
_dictionary.title test.dic
save_thing
  _category.id thing
  _category.mandatory_code no
  _category_key.name '_thing.id'
save_
save__thing.id
  _item.name '_thing.id'
  _item.category_id thing
  _item.mandatory_code yes
save_
save__thing.name
  _item.name '_thing.name'
  _item.category_id thing
  _item.mandatory_code yes
  _pdbx_item.name '_thing.name'
  _pdbx_item.mandatory_code no
save_
save__thing.size
  _item.name '_thing.size'
  _item.category_id thing
  _item.mandatory_code no
  _pdbx_item.mandatory_code yes
save_
save__thing.Mixed_Case
  _item.name '_thing.Mixed_Case'
  _item.category_id thing
  _item.mandatory_code no
save_
save_other
  _category.id other
  _category.mandatory_code no
  _category_key.name '_other.id'
save_
save__other.id
  _item.name '_other.id'
  _item.category_id other
  _item.mandatory_code yes
  _pdbx_item.mandatory_code no
save_
save__other.note
  _item.name '_other.note'
  _item.category_id other
  _item.mandatory_code no
save_
"""

    def test_mandatory_profiles(self):
        def messages(ddl, text):
            msg_list = []
            ddl.set_logger(lambda msg: msg_list.append(msg))
            ok = ddl.validate_cif(cif.read_string(text))
            return ok, msg_list
        ddl = cif.Ddl(logger=(None, 0))
        ddl.read_ddl(cif.read_string(self.PROFILE_TEST_DIC))
        Kind = cif.DdlIssue.Kind

        # archive (default): _item.mandatory_code
        self.assertEqual(messages(ddl, 'data_a _thing.id 1'),
                         (False, ['[a] missing mandatory tag: _thing.name']))
        self.assertEqual(messages(ddl, 'data_a _thing.id 1 _thing.name ?'),
                         (True, []))
        # deposition: _pdbx_item.mandatory_code where given
        ddl.mandatory_profiles = ['deposition']
        self.assertEqual(messages(ddl, 'data_a _thing.id 1'),
                         (False, ['[a] missing mandatory tag: _thing.size'
                                  ' (deposition)']))
        # both; each item is reported once, with the profiles requiring it
        ddl.mandatory_profiles = ['archive', 'deposition']
        doc = cif.read_string('data_a _thing.name x')
        ddl.set_logger((None, 0))
        issues = ddl.find_issues(doc)
        self.assertEqual([(i.kind, i.tag, i.profiles) for i in issues],
                         [(Kind.MissingItem, '_thing.id', 'archive, deposition'),
                          (Kind.MissingItem, '_thing.size', 'deposition'),
                          (Kind.MissingKey, '_thing.id', 'archive, deposition')])
        self.assertEqual(issues[0].message,
                         'missing mandatory tag: _thing.id (archive, deposition)')
        doc = cif.read_string('data_a _thing.id 1')
        self.assertEqual([i.profiles for i in ddl.find_issues(doc)],
                         ['archive', 'deposition'])
        # a key that deposition says no for is required only by archive
        doc = cif.read_string('data_a _other.note x')
        self.assertEqual([(i.kind, i.tag, i.profiles) for i in ddl.find_issues(doc)],
                         [(Kind.MissingItem, '_other.id', 'archive'),
                          (Kind.MissingKey, '_other.id', 'archive')])
        # a profile listed twice is checked once
        ddl.mandatory_profiles = ['deposition', 'deposition']
        self.assertEqual(messages(ddl, 'data_a _thing.id 1'),
                         (False, ['[a] missing mandatory tag: _thing.size'
                                  ' (deposition)']))
        ddl.mandatory_profiles = ['archive', 'archive']
        self.assertEqual(messages(ddl, 'data_a _thing.id 1'),
                         (False, ['[a] missing mandatory tag: _thing.name']))

        # user profiles
        names = ddl.read_mandatory_profiles(cif.read_string("""\
data_progx
_gemmi_profile.base none
loop_
_gemmi_profile_item.name
_gemmi_profile_item.mandatory_code
'_thing.size' value
loop_
_gemmi_profile_category.id
_gemmi_profile_category.mandatory_code
other yes
data_nokey
loop_
_gemmi_profile_item.name
_gemmi_profile_item.mandatory_code
'_thing.id' no
"""))
        self.assertEqual(names, ['progx', 'nokey'])
        ddl.mandatory_profiles = ['progx']
        doc_text = 'data_a\nloop_ _thing.id _thing.size\n1 5\n2 ?\n3 .\n'
        self.assertEqual(messages(ddl, doc_text), (False, [
            'string:2 [a] mandatory tag without value: _thing.size'
            ' (2 of 3 values are ? or .) (progx)',
            '[a] missing mandatory category: other (progx)']))
        self.assertEqual(messages(ddl, 'data_a _thing.size 5 _other.id 1'),
                         (False, ['[a] missing category key: _thing.id (progx)']))
        # tags are case-insensitive, in profiles and in files
        ddl.read_mandatory_profiles(cif.read_string(
            "data_mixed _gemmi_profile.base none loop_ _gemmi_profile_item.name "
            "_gemmi_profile_item.mandatory_code '_THING.mixed_case' value"))
        ddl.mandatory_profiles = ['mixed']
        self.assertEqual(messages(ddl, 'data_a _thing.id 1 _thing.MIXED_case ?'),
                         (False, ['string:1 [a] mandatory tag without value: '
                                  '_thing.mixed_case (1 of 1 values are ? or .) (mixed)']))
        self.assertEqual(messages(ddl, 'data_a _thing.id 1 _thing.MIXED_case x'),
                         (True, []))
        # a profile that says no for a key item excuses the missing key
        ddl.mandatory_profiles = ['nokey']
        self.assertEqual(messages(ddl, 'data_a _thing.name x'), (True, []))

        # errors
        ddl.mandatory_profiles = ['unknown']
        with self.assertRaises(RuntimeError):
            ddl.validate_cif(cif.read_string('data_a _thing.id 1'))
        bad_profiles = [
            'data_p1 loop_ _gemmi_profile_item.name '
            '_gemmi_profile_item.mandatory_code "_thing.colour" yes',
            'data_p2 loop_ _gemmi_profile_item.name '
            '_gemmi_profile_item.mandatory_code "_thing.size" maybe',
            'data_p3 loop_ _gemmi_profile_category.id '
            '_gemmi_profile_category.mandatory_code other value',
            'data_p4 _gemmi_profile.base everything',
            'data_progx _gemmi_profile.base none',
            'data_archive _gemmi_profile.base none',
            # an item given twice, also in different case
            'data_p5 loop_ _gemmi_profile_item.name _gemmi_profile_item.mandatory_code'
            ' "_thing.size" yes "_thing.size" no',
            'data_p6 loop_ _gemmi_profile_item.name _gemmi_profile_item.mandatory_code'
            ' "_thing.size" yes "_THING.SIZE" no',
        ]
        for text in bad_profiles:
            with self.assertRaises(RuntimeError):
                ddl.read_mandatory_profiles(cif.read_string(text))
        # a document without blocks has no profiles
        self.assertEqual(ddl.read_mandatory_profiles(cif.read_string('# none')), [])

if __name__ == '__main__':
    unittest.main()
