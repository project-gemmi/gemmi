#!/usr/bin/env python
# -*- coding: utf-8 -*-

import io
import json
import unittest

from gemmi import cif
from common import full_path

def nonempty_lines(s):
    return [line for line in s.splitlines() if line and line[0] != '#']

class TestCifAsJson(unittest.TestCase):
    def test_misc(self):
        basename = full_path('misc')
        cif_doc = cif.read_file(basename + '.cif')
        json_str = cif_doc.as_json()
        json_from_cif = json.loads(json_str)
        with io.open(basename + '.json', encoding='utf-8') as f:
            reference_json = json.load(f)
        self.assertEqual(json_from_cif, reference_json)

    def test_cif_as_string(self):
        with open(full_path('misc.cif'), 'rb') as f:
            cif_orig = f.read().decode('utf-8').replace('\r\n', '\n')
        cif_doc = cif.read_string(cif_orig)
        formatting_changes = {
            '# comment\n': '',
            '_x _y _z': '_x\n_y\n_z',
            '_b 2 3 4': '_b\n2\n3\n4',
            'pdbx_details    ': 'pdbx_details ',
        }
        for k, v in formatting_changes.items():
            cif_orig = cif_orig.replace(k, v)
        cif_out = cif_doc.as_string()
        self.assertListEqual(nonempty_lines(cif_orig), nonempty_lines(cif_out))

    def test_options(self):
        doc = cif.read_string('data_OnE loop_ _TwO 2 _ZeRo 0')
        j1 = json.loads(doc.as_json())
        self.assertEqual(j1, {'one': {'_two': [2], '_zero': 0}})
        j2 = json.loads(doc.as_json(lowercase_names=False))
        self.assertEqual(j2, {'OnE': {'_TwO': [2], '_ZeRo': 0}})

    def test_json_number_normalization(self):
        # JSON requires a digit before decimal point, CIF allows -.99 and .04
        doc = cif.read_string('data_test _a -.99 _b .04 _c -.04 _d +.5')
        json_str = doc.as_json()
        # The JSON must be parseable by standard parser
        parsed = json.loads(json_str)
        self.assertEqual(parsed, {'test': {'_a': -0.99, '_b': 0.04,
                                           '_c': -0.04, '_d': 0.5}})

    def test_json_numberlike_id(self):
        # PDB-code-shaped tokens quote as strings; other exponents stay
        # numeric (#444, review on #445)
        doc = cif.read_string(
            'data_6E72 _entry.id 6E72 _a 1.2E3 _b 2e4 _c 1E5 _d -3E5 '
            '_e 2E+6 _f 12E3 _g 6e72')
        parsed = json.loads(doc.as_json())
        self.assertEqual(parsed, {'6e72': {'_entry.id': '6E72',
                                           '_a': 1200.0, '_b': 20000.0,
                                           '_c': 100000.0, '_d': -300000.0,
                                           '_e': 2000000.0, '_f': '12E3',
                                           '_g': '6e72'}})

class TestMmjson(unittest.TestCase):
    def test_read_1pfe(self):
        path = full_path('1pfe.json')
        doc = cif.read_mmjson(path)
        self.assertEqual(doc[0].find_value('_entry.id'), '1PFE')
        output_json = json.loads(doc.as_json(mmjson=True))
        with io.open(path, encoding='utf-8') as f:
            input_json = json.load(f)
        # We don't preserve the type information from json and some strings
        # are written back as numbers.
        # Here we convert them to strings before comparison.
        for category_name, category in output_json["data_1PFE"].items():
            ref_category = input_json["data_1PFE"][category_name]
            for tag, values in category.items():
                ref_values = ref_category[tag]
                if ref_values != values:
                    for n, value in enumerate(values):
                        if value is not None:
                            values[n] = str(value)
        self.assertEqual(output_json, input_json)

    def test_read_3wup(self):
        path = full_path('3wup.json.gz')
        doc = cif.read_mmjson(path)
        self.assertEqual(doc[0].find_value('_entry.id'), '3WUP')

    def test_read_bytes(self):
        doc = cif.read_mmjson_string(b'{"data_1PFE":{"entry":{"id":["1ABC"]}}}')
        self.assertEqual(doc[0].find_value('_entry.id'), '1ABC')

    def test_array_values(self):
        # mmJSON from PDBj can have arrays as values (e.g. int-range)
        doc = cif.read_mmjson_string(
            b'{"data_X":{"cat":{"range":[[1,5]],'
            b'"acc":[["P12345","Q67890","R11111"]]}}}')
        block = doc.sole_block()
        self.assertEqual(block.find_value('_cat.range'), "'1 5'")
        self.assertEqual(block.find_value('_cat.acc'),
                         "'P12345 Q67890 R11111'")

    def test_array_values_of_other_types(self):
        doc = cif.read_mmjson_string(
            b'{"data_X":{"cat":{"a":[[null,2],["x"]],"b":[[true,false],[]]}}}')
        loop = doc.sole_block().find_loop('_cat.a').get_loop()
        self.assertEqual(list(loop.values), ["'? 2'", "'YES NO'", 'x', "''"])
        for value in [b'[[1]]', b'{"x":1}']:
            with self.assertRaises(RuntimeError):
                cif.read_mmjson_string(
                    b'{"data_X":{"cat":{"a":[[' + value + b']]}}}')

if __name__ == '__main__':
    unittest.main()
