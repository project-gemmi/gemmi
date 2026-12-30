
#include "doctest.h"

#include <algorithm>
#include <gemmi/read_cif.hpp>
#include <gemmi/refln.hpp>     // for ReflnBlock
#include <gemmi/intensit.hpp>  // for Intensities
#include <gemmi/ddl.hpp>
#include <gemmi/mmcif.hpp>

namespace cif = gemmi::cif;

template<typename T> void check_with_two_elements(T duo) {
  typename T::const_iterator it;
  it = duo.begin();
  CHECK_EQ(it++, duo.begin());
  CHECK_EQ(++it, duo.end());
  CHECK_EQ(it--, duo.end());
  CHECK_EQ(--it, duo.begin());
  typename T::const_iterator cit;
  const T& cduo = duo;
  cit = cduo.end();
  cit = it;
  CHECK_EQ(cit == it, true);
  CHECK_EQ(cit != it, false);
  std::string first = duo[0];
  std::string second = duo[1];
  std::string rev[2];
  std::reverse_copy(duo.begin(), duo.end(), rev);
  CHECK_EQ(rev[0], second);
  CHECK_EQ(rev[1], first);
  std::reverse(duo.begin(), duo.end());
  CHECK_EQ(duo[0], second);
  CHECK_EQ(duo[1], first);
  std::fill(duo.begin(), duo.end(), "filler");
  CHECK_EQ(std::count(duo.begin(), duo.end(), "filler"), 2);
}

TEST_CASE("cif::Column iterators") {
  cif::Document doc = cif::read_string("data_1"
          " loop_ _a _b _c _d a1 b1 c1 d1 a2 b2 c2 d2"
          " _pair 1");
  cif::Block& block = doc.blocks[0];
  {
    cif::Column col_c = block.find_loop("_c");
    CHECK_EQ(col_c.length(), 2);
    CHECK_EQ(col_c.at(0), "c1");
    CHECK_EQ(col_c.at(1), "c2");
    CHECK_EQ(std::count(col_c.begin(), col_c.end(), "c2"), 1);
    check_with_two_elements(col_c);
  }
  {
    cif::Table tab = block.find({"_b", "_d"});
    CHECK_EQ(tab.length(), 2);
    CHECK_EQ(tab.width(), 2);
    CHECK_EQ(tab.at(0).at(0), "b1");
    CHECK_EQ(tab.at(1).at(1), "d2");
    CHECK_EQ(tab.at(1).at(0), "b2");
    CHECK_EQ(tab.column(0).at(1), "b2");
    CHECK_EQ(tab.find_column("_d").at(0), "d1");
    cif::Table::Row row = tab.at(1);
    CHECK_EQ(row.at(0), "b2");
    CHECK_EQ(row.at(1), "d2");
    CHECK_EQ(std::count(row.begin(), row.end(), "d2"), 1);
    check_with_two_elements(row);
  }
  {
    cif::Column col_a = block.find({"_a"}).column(0);
    CHECK_EQ(col_a.at(0), "a1");
    CHECK_EQ(col_a.at(1), "a2");
    check_with_two_elements(col_a);
  }
}

TEST_CASE("cif::Block::init_loop") {
  cif::Document doc = cif::read_string("data_1 _m.a 1 _m.b 2 _m.c 3 "
                                       "loop_ _p.u _p.v _p.w 5 6 7");
  cif::Block& block = doc.blocks[0];
  block.init_loop("_x.", {"one", "two"}).add_row({"1", "2"});
  CHECK_EQ(block.find_loop("_x.one").at(0), "1");
  block.init_loop("_m.", {"b"}).add_row({"10"});
  block.find({"_m.b"}).erase();
  CHECK_EQ(block.find_values("_m.b").item(), nullptr);
  CHECK_EQ(*block.find_value("_m.a"), "1");
  block.init_mmcif_loop("_m.", {"c"}).add_row({"20"});
  CHECK_EQ(block.find_value("_m.a"), nullptr);
  block.init_loop("_p.", {"x"}).add_row({"10"});
  CHECK_EQ(block.find_values("_p.x").at(0), "10");
  CHECK_EQ(block.find_values("_p.u").at(0), "5");
  block.set_pair("_p.v", "30");
  CHECK_EQ(block.find_values("_p.u").item(), nullptr);
  CHECK_EQ(block.find_values("_p.v").at(0), "30");
}

TEST_CASE("DDL2 repeated invalid values are each reported") {
  cif::Ddl ddl;
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& s) { messages.push_back(s); };
  ddl.logger.threshold = 5;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "save_a\n_item.name '_a.v'\n"
      "loop_\n_item_enumeration.value\nA\nB\nsave_\n"));
  CHECK(ddl.validate_cif(cif::read_string("data_x\nloop_\n_a.v\nA A B B")));
  CHECK(messages.empty());
  // every invalid value is reported, repeated ones too, and the allowed values
  // are listed only with the first one; a value that only has the size of the
  // previous valid one is checked
  struct Case { const char* values; std::vector<std::string> bad; };
  for (const Case& c : {Case{"A A BAD BAD WORSE", {"BAD", "BAD", "WORSE"}},
                        Case{"BAD BAD A", {"BAD", "BAD"}}, Case{"A C C", {"C", "C"}}}) {
    messages.clear();
    CHECK_FALSE(ddl.validate_cif(cif::read_string(
        std::string("data_x\nloop_\n_a.v\n") + c.values)));
    REQUIRE(messages.size() == c.bad.size());
    for (size_t i = 0; i != messages.size(); ++i)
      CHECK(messages[i].find(c.bad[i] + (i == 0 ? " is not one of the allowed values:"
                                                : " is not one of the allowed values (see above)"))
            != std::string::npos);
  }
}

TEST_CASE("DDL2 repeated codes and plain decimals still report invalid values") {
  cif::Ddl ddl;
  ddl.use_mandatory = ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "loop_\n_item_type_list.code\n_item_type_list.construct\ncode '[A-Z]+'\n"
      "save_a\n_item.name '_a.c'\n_item_type.code code\nsave_\n"
      "save_b\n_item.name '_a.v'\n_item_type.code float\nsave_\n"));
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& s) { messages.push_back(s); };
  CHECK_FALSE(ddl.validate_cif(cif::read_string(
      "data_x\nloop_\n_a.c _a.v\nA +.5 B -2. A 1.2(3) C 4e2 bad -.\n")));
  REQUIRE(messages.size() == 2);
  CHECK(messages[0].find("bad does not match") != std::string::npos);
  CHECK(messages[1].find("expected number, got: -.") != std::string::npos);
}

TEST_CASE("DDL2 repeated values see changes made by a logger callback") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "save_a\n_item.name '_a.v'\nloop_\n_item_enumeration.value\nA\nB\nsave_\n"
      "save_b\n_item.name '_a.w'\nloop_\n_item_enumeration.value\nA\nB\nsave_\n"));
  auto doc = cif::read_string("data_x\nloop_\n_a.v _a.w\nA A\nA A\nBAD BAD\n");
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& msg) {
    messages.push_back(msg);
    // the next column has not been checked yet; make its last value valid
    doc.blocks[0].find_values("_a.w")[2] = "B";
  };
  CHECK_FALSE(ddl.validate_cif(doc));
  REQUIRE(messages.size() == 1);
  CHECK(messages[0].find("_a.v: BAD is not one") != std::string::npos);
  messages.clear();
  ddl.logger.callback = [&](const std::string& msg) {
    messages.push_back(msg);
    throw std::runtime_error(msg);
  };
  doc.blocks[0].find_values("_a.w")[2] = "BAD";
  CHECK_THROWS_AS(ddl.validate_cif(doc), std::runtime_error);
  CHECK(messages.size() == 1);
}

TEST_CASE("DDL2 values cached as valid are checked again after a logged message") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "save_a\n_item.name '_a.v'\nloop_\n_item_enumeration.value\nA\nB\nsave_\n"));
  auto doc = cif::read_string("data_x\nloop_\n_a.v\nA BAD WORSE\n");
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& msg) {
    messages.push_back(msg);
    // the first value, already found valid, now equals the next value
    doc.blocks[0].find_values("_a.v")[0] = "WORSE";
  };
  CHECK_FALSE(ddl.validate_cif(doc));
  REQUIRE(messages.size() == 2);
  CHECK(messages[0].find("_a.v: BAD is not one") != std::string::npos);
  CHECK(messages[1].find("_a.v: WORSE is not one") != std::string::npos);
}

TEST_CASE("DDL2 values cached as valid in hashed slots are checked again after a logged message") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "loop_\n_item_type_list.code\n_item_type_list.construct\ncode '[A-Z0-9]+'\n"
      "save_a\n_item.name '_a.c'\n_item_type.code code\nsave_\n"));
  // enough distinct valid values to fill (almost surely) every slot of the cache
  const int n = 3000;
  std::string text = "data_x\nloop_\n_a.c\n";
  for (int i = 0; i != n; ++i)
    text += "A" + std::to_string(i) + "\n";
  text += "bad\nworse\n";
  auto doc = cif::read_string(text);
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& msg) {
    messages.push_back(msg);
    // the values already found valid now equal the next value
    cif::Column col = doc.blocks[0].find_values("_a.c");
    for (int i = 0; i != n; ++i)
      col[i] = "worse";
  };
  CHECK_FALSE(ddl.validate_cif(doc));
  REQUIRE(messages.size() == 2);
  CHECK(messages[0].find("_a.c: bad does not match") != std::string::npos);
  CHECK(messages[1].find("_a.c: worse does not match") != std::string::npos);
}

TEST_CASE("DDL2 invalid values in text fields are reported in full") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "loop_\n_item_type_list.code\n_item_type_list.construct\ncode '[A-Z]+'\n"
      "save_a\n_item.name '_a.c'\n_item_type.code code\nsave_\n"
      "save_b\n_item.name '_a.e'\nloop_\n_item_enumeration.value\nA\nB\nsave_\n"));
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& s) { messages.push_back(s); };
  CHECK_FALSE(ddl.validate_cif(cif::read_string(
      "data_x\nloop_\n_a.c _a.e\nbad bad\n;x\ny\n;\n;x\ny\n;\n")));
  REQUIRE(messages.size() == 4);
  CHECK(messages[1].find("_a.c: ;x\ny\n; does not match the code regex") != std::string::npos);
  CHECK(messages[2].find("_a.e: bad is not one of the allowed values:\n") != std::string::npos);
  CHECK(messages[3].find("_a.e: ;x\ny\n; is not one of the allowed values (see above)")
        != std::string::npos);
}

TEST_CASE("mmCIF residue fields changing between consecutive atoms") {
  auto doc = cif::read_string(R"(data_test
loop_
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_seq_id
_atom_site.auth_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.pdbx_PDB_model_num
1 C CA . ALA A 1 10 ? 0 0 0 1
2 N N  . ALA A 1 10 ? 1 0 0 1
3 C CA . ALA A 2 10 A 2 0 0 1
4 C CA . SER A 2 10 A 3 0 0 1
5 C CA . SER A 3  . A 4 0 0 1
6 C CA . ALA A 4 12 ? 5 0 0 1
7 N N  . ALA A 2 10 a 6 0 0 1
8 N N  . SER A 3  3 A 7 0 0 1
9 N N  . ALA A 4 12 ? 8 0 0 1
10 C CA . ALA B 2 10 a 9 0 0 1
11 N N  . ALA 'B' 2 10 a 10 0 0 1
12 C CA . ALA 'B' 2 10 a 11 0 0 2
)");
  auto st = gemmi::make_structure_from_block(doc.sole_block());
  REQUIRE_EQ(st.models.size(), 2);
  REQUIRE_EQ(st.models[0].chains.size(), 2);
  CHECK_EQ(st.models[0].chains[1].residues.at(0).atoms.size(), 2);
  CHECK_EQ(st.models[1].chains.at(0).residues.at(0).atoms.at(0).serial, 12);
  const auto& residues = st.models.at(0).chains.at(0).residues;
  REQUIRE_EQ(residues.size(), 5);
  CHECK_EQ(residues[0].atoms.size(), 2);
  CHECK_EQ(residues[1].seqid.icode, 'A');
  REQUIRE_EQ(residues[1].atoms.size(), 2);
  CHECK_EQ(residues[1].atoms[1].serial, 7);
  CHECK_EQ(residues[2].name, "SER");
  CHECK_EQ(*residues[3].seqid.num, 3);
  CHECK_EQ(residues[3].atoms.at(1).serial, 8);
  CHECK_EQ(*residues[4].seqid.num, 12);
  CHECK_EQ(residues[4].atoms.at(1).serial, 9);
}

TEST_CASE("Intensities::import_f_squared_from_mmcif") {
  cif::Document doc = cif::read_string(
      "data_r\n"
      "_cell.length_a 10 _cell.length_b 10 _cell.length_c 10\n"
      "_cell.angle_alpha 90 _cell.angle_beta 90 _cell.angle_gamma 90\n"
      "_symmetry.space_group_name_H-M 'P 1'\n"
      "loop_ _refln.index_h _refln.index_k _refln.index_l\n"
      "_refln.F_meas_au _refln.F_meas_sigma_au\n"
      "1 0 0 10 0.5\n"
      "0 1 0 4 0.25\n");
  gemmi::ReflnBlock rblock(std::move(doc.blocks.at(0)));
  gemmi::Intensities intensities;
  intensities.import_f_squared_from_mmcif(rblock);
  REQUIRE(intensities.data.size() == 2);
  // I = F^2 and sigma(I) = 2 F sigma(F)
  CHECK(intensities.data[0].value == doctest::Approx(100.));
  CHECK(intensities.data[0].sigma == doctest::Approx(10.));
  CHECK(intensities.data[1].value == doctest::Approx(16.));
  CHECK(intensities.data[1].sigma == doctest::Approx(2.));
}

TEST_CASE("DDL2 scalar uniqueness preserves lexical keys") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "save_category\n_category.id a\n_category_key.name '_a.id'\nsave_\n"
      "save_item\n_item.name '_a.id'\nsave_\n"));
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& message) { messages.push_back(message); };
  auto check = [&](const char* values, const char* expected) {
    messages.clear();
    CHECK(ddl.validate_cif(cif::read_string(std::string("data_x\nloop_\n_a.id\n") +
                                          values)));
    REQUIRE(messages.size() == (expected ? 1 : 0));
    if (expected)
      CHECK(messages[0] == expected);
  };
  check("0 1 1 2 2", "[x] category a has 2 duplicated keys, first one:\n  id=1");
  check("1 2 1 01 +1 '1' 01 ? . ''",
        "[x] category a has 5 duplicated keys, first one:\n  id=1");
  check("999999999 0 999999999",
        "[x] category a has 1 duplicated key:\n  id=999999999");
  // only digits, but not canonical decimal numbers: 01 is not 1, 4294967297
  // does not wrap around to 1
  check("1 01 001 10 010 0 00", nullptr);
  check("1 4294967297 5", nullptr);
  // 16 rows: the numbers below 64 are checked in a bitmap, 64 is not
  check("0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 64", nullptr);
  check("0 1 2 3 4 5 6 7 8 9 10 11 12 13 63 63", "[x] category a has 1 duplicated key:\n  id=63");
}

TEST_CASE("DDL2 canonical integer tuples preserve ordered lexical keys") {
  cif::Ddl ddl;
  ddl.use_mandatory = false;
  ddl.read_ddl(cif::read_string(
      "data_d\n_dictionary.title test\n_dictionary.version 1\n"
      "save_category\n_category.id a\n"
      "loop_\n_category_key.name\n'_a.h' '_a.k' '_a.l'\nsave_\n"
      "save_h\n_item.name '_a.h'\nsave_\n"
      "save_k\n_item.name '_a.k'\nsave_\n"
      "save_l\n_item.name '_a.l'\nsave_\n"));
  std::vector<std::string> messages;
  ddl.logger.callback = [&](const std::string& message) { messages.push_back(message); };
  auto check = [&](const char* tuples, const char* expected) {
    messages.clear();
    CHECK(ddl.validate_cif(cif::read_string(std::string(
        "data_x\nloop_\n_a.l\n_a.h\n_a.k\n") + tuples)));
    REQUIRE(messages.size() == (expected ? 1 : 0));
    if (expected)
      CHECK(messages[0] == expected);
  };
  check("0 -1048576 1048575\n0 1048575 -1048576\n0 -1048576 1048575\n0 1048575 -1048576",
        "[x] category a has 2 duplicated keys, first one:\n  h=-1048576 + k=1048575 + l=0");
  check("0 -1 2\n0 -1 2\n0 -01 2\n0 1048576 2\n0 '-1' 2\n0 -01 2\n? . 2\n. ? 2",
        "[x] category a has 4 duplicated keys, first one:\n  h=-1 + k=2 + l=0");
  check("0 0 0\n0 -0 0\n0 +0 0\n0 00 0\n0 '0' 0",
        "[x] category a has 1 duplicated key:\n  h='0' + k=0 + l=0");
  // An out-of-range field must not spill into the adjacent field.
  check("0 1 0\n0 -1 0\n0 0 0", nullptr);
  check("-0 -0 -0\n-0 -0 0\n0 0 0", nullptr);
  check("0 0 1048576\n0 -1 0", nullptr);
}
