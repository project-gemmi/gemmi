
#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <utility>
#include <gemmi/json.hpp>
#include <gemmi/mmcif.hpp>
#include <gemmi/read_cif.hpp>
#include <gemmi/refln.hpp>     // for ReflnBlock
#include <gemmi/intensit.hpp>  // for Intensities
#include <gemmi/to_cif.hpp>
#include <gemmi/to_json.hpp>
#include <gemmi/to_mmcif.hpp>
#include <gemmi/ddl.hpp>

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

namespace {

gemmi::Structure make_atom_site_fixture() {
  gemmi::Structure st;
  st.name = "precision";
  st.models.emplace_back(1);
  st.models[0].chains.emplace_back("A");
  st.models[0].chains[0].residues.emplace_back();
  gemmi::Residue& residue = st.models[0].chains[0].residues[0];
  residue.name = "GLY";
  residue.seqid = gemmi::SeqId(1, ' ');
  residue.subchain = "A";
  for (const char* name : {"N", "CA", "C", "O", "OXT"}) {
    gemmi::Atom atom;
    atom.name = name;
    atom.element = gemmi::Element(std::string(1, name[0]));
    residue.atoms.push_back(atom);
  }
  return st;
}

std::vector<gemmi::Atom>& fixture_atoms(gemmi::Structure& st) {
  return st.models.at(0).chains.at(0).residues.at(0).atoms;
}

std::string write_atom_site_document(const cif::Document& doc, bool mmjson) {
  std::ostringstream stream;
  if (mmjson)
    cif::write_mmjson_to_stream(stream, doc);
  else
    cif::write_cif_to_stream(stream, doc);
  return stream.str();
}

gemmi::Structure read_atom_site_document(std::string text, bool mmjson) {
  cif::Document doc = mmjson ? cif::read_mmjson_insitu(&text[0], text.size())
                             : cif::read_string(text);
  return gemmi::make_structure_from_block(doc.sole_block());
}

} // namespace

TEST_CASE("atom-site round-trip precision") {
  using Double = std::numeric_limits<double>;
  using Float = std::numeric_limits<float>;
  gemmi::Structure st = make_atom_site_fixture();
  std::vector<gemmi::Atom>& atoms = fixture_atoms(st);
  atoms[0].occ = 0.5f;
  atoms[1].pos.x = std::nextafter(1.0, 0.0);
  atoms[1].occ = std::nextafter(0.5f, 1.0f);
  atoms[2].pos = gemmi::Position(-1.2345678901234567, 12.345678901234567, -0.0);
  atoms[2].occ = -0.0f;
  atoms[3].pos = gemmi::Position(Double::max(), Double::lowest(), Double::denorm_min());
  atoms[3].occ = Float::max();
  atoms[4].pos = gemmi::Position(Double::min(), -Double::denorm_min(), Double::epsilon());
  atoms[4].occ = Float::denorm_min();
  atoms[0].b_iso = std::nextafter(20.f, 21.f);
  atoms[1].b_iso = -0.f;
  atoms[2].aniso = {Float::min(), Float::max(), Float::denorm_min(),
                    -0.f, std::nextafter(1.f, 2.f), std::nextafter(1.f, 0.f)};
  atoms[4].aniso = {0.12345678f, 0.23456789f, 0.34567891f,
                    -0.012345678f, 0.045678912f, -0.091234567f};
  CHECK_FALSE(gemmi::MmcifOutputGroups(false).exact_numbers);
  CHECK_FALSE(gemmi::MmcifOutputGroups(true).exact_numbers);

  gemmi::MmcifOutputGroups groups(true);
  cif::Document conventional = gemmi::make_mmcif_document(st);
  cif::Document explicit_conventional = gemmi::make_mmcif_document(st, groups);
  groups.exact_numbers = true;
  cif::Document precise = gemmi::make_mmcif_document(st, groups);
  cif::Loop* conventional_loop = conventional.sole_block().find_loop("_atom_site.id").get_loop();
  cif::Loop* precise_loop = precise.sole_block().find_loop("_atom_site.id").get_loop();
  REQUIRE(conventional_loop);
  REQUIRE(precise_loop);
  CHECK(conventional_loop->tags == precise_loop->tags);
  CHECK_EQ(conventional.sole_block().find_loop("_atom_site.Cartn_x").at(1), "1");
  CHECK_EQ(conventional.sole_block().find_loop("_atom_site.Cartn_x").at(2), "-1.23456789");
  CHECK_EQ(conventional.sole_block().find_loop("_atom_site.occupancy").at(1), "0.5");

  for (bool mmjson : {false, true}) {
    CAPTURE(mmjson);
    std::string default_text = write_atom_site_document(conventional, mmjson);
    CHECK_EQ(default_text, write_atom_site_document(explicit_conventional, mmjson));
    gemmi::Structure rounded = read_atom_site_document(default_text, mmjson);
    const auto& rounded_atoms = fixture_atoms(rounded);
    REQUIRE_EQ(rounded_atoms.size(), atoms.size());
    CHECK_LT(atoms[0].pos.dist_sq(atoms[1].pos), 1.0);
    CHECK_GE(rounded_atoms[0].pos.dist_sq(rounded_atoms[1].pos), 1.0);
    CHECK_NE(atoms[0].occ, atoms[1].occ);
    CHECK_EQ(rounded_atoms[0].occ, rounded_atoms[1].occ);

    std::string text = write_atom_site_document(precise, mmjson);
    for (int cycle = 0; cycle < 3; ++cycle) {
      gemmi::Structure restored = read_atom_site_document(text, mmjson);
      const auto& restored_atoms = fixture_atoms(restored);
      REQUIRE_EQ(restored_atoms.size(), atoms.size());
      for (size_t i = 0; i < atoms.size(); ++i) {
        CAPTURE(i);
        CHECK_EQ(restored_atoms[i].pos.x, atoms[i].pos.x);
        CHECK_EQ(restored_atoms[i].pos.y, atoms[i].pos.y);
        CHECK_EQ(restored_atoms[i].pos.z, atoms[i].pos.z);
        CHECK_EQ(restored_atoms[i].occ, atoms[i].occ);
        CHECK_EQ(restored_atoms[i].b_iso, atoms[i].b_iso);
        CHECK(restored_atoms[i].aniso.elements_pdb() == atoms[i].aniso.elements_pdb());
      }
      CHECK(std::signbit(restored_atoms[2].pos.z));
      CHECK(std::signbit(restored_atoms[2].occ));
      CHECK(std::signbit(restored_atoms[1].b_iso));
      CHECK(std::signbit(restored_atoms[2].aniso.u12));
      CHECK_LT(restored_atoms[0].pos.dist_sq(restored_atoms[1].pos), 1.0);
      CHECK_NE(restored_atoms[0].occ, restored_atoms[1].occ);
      std::string next_text = write_atom_site_document(
          gemmi::make_mmcif_document(restored, groups), mmjson);
      CHECK_EQ(next_text, text);
      text = std::move(next_text);
    }
  }
}

TEST_CASE("exact numbers preserve omission of zero-trace displacement tensors") {
  gemmi::Structure st = make_atom_site_fixture();
  fixture_atoms(st)[0].aniso = {1.f, -1.f, 0.f, 0.5f, 0.f, 0.f};
  gemmi::MmcifOutputGroups groups(true);
  for (bool exact : {false, true}) {
    groups.exact_numbers = exact;
    auto doc = gemmi::make_mmcif_document(st, groups);
    CHECK_FALSE(doc.sole_block().has_tag("_atom_site_anisotrop.id"));
  }
}

TEST_CASE("atom-site round-trip precision keeps nonfinite semantics") {
  gemmi::Structure st = make_atom_site_fixture();
  auto& atoms = fixture_atoms(st);
  atoms[0].pos = gemmi::Position(std::numeric_limits<double>::infinity(),
                                -std::numeric_limits<double>::infinity(), NAN);
  atoms[0].occ = std::numeric_limits<float>::infinity();
  atoms[1].occ = -std::numeric_limits<float>::infinity();
  atoms[2].occ = NAN;
  atoms[2].b_iso = NAN;
  atoms[2].aniso = {1.f, 1.f, 1.f, NAN, 0.f, 0.f};

  gemmi::MmcifOutputGroups groups(true);
  auto conventional = gemmi::make_mmcif_document(st, groups);
  groups.exact_numbers = true;
  auto precise = gemmi::make_mmcif_document(st, groups);
  for (bool mmjson : {false, true}) {
    CAPTURE(mmjson);
    std::string text = write_atom_site_document(precise, mmjson);
    CHECK_EQ(text, write_atom_site_document(conventional, mmjson));
    auto restored = read_atom_site_document(text, mmjson);
    const auto& restored_atoms = fixture_atoms(restored);
    REQUIRE_EQ(restored_atoms.size(), atoms.size());
    CHECK(std::isnan(restored_atoms[0].pos.x));
    CHECK(std::isnan(restored_atoms[0].pos.y));
    CHECK(std::isnan(restored_atoms[0].pos.z));
    CHECK(std::isnan(restored_atoms[0].occ));
    CHECK(std::isnan(restored_atoms[1].occ));
    CHECK(std::isnan(restored_atoms[2].occ));
  }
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
