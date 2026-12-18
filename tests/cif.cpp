
#include "doctest.h"

#include <algorithm>
#include <sstream>
#include <gemmi/cif.hpp>
#include <gemmi/read_cif.hpp>
#include <gemmi/refln.hpp>     // for ReflnBlock
#include <gemmi/intensit.hpp>  // for Intensities

namespace cif = gemmi::cif;

TEST_CASE("syntax check at loop boundaries") {
  const std::string prefix = "data_x\nloop_\n_a\n"
                             "1  2 0 0  915.6 3.686\r\n"
                             "2  0 2 0  558.4 3.093\n";
  std::string msg;
  auto check = [&](const std::string& s) {
    cif::pegtl::memory_input<> in(s, "loop");
    return cif::try_parse(in, &msg);
  };
  CHECK(check(prefix + "abc_def 'two words' # comment\nstop_"));
  CHECK(check(prefix + ";text\n;\n_tag 3"));
  CHECK(check(prefix + "1 2 3"));
  CHECK_FALSE(check(prefix + "'bad\n"));
  CHECK_EQ(msg, "loop:6:4(" + std::to_string(prefix.size() + 4)
                + "): unterminated 'string'");

  // Exercise the 32-byte block loop (>=64-byte ordinary row without \r).
  const std::string long_rows =
      "data_x\nloop_\n_a\n"
      "10 20 30 40 50 60 70 80 90 100 110 120 130 140 150 160 170 180 190 200\n"
      "210 220 230 240 250 260 270 280 290 300 310 320 330 340 350 360 370 380\n";
  CHECK(check(long_rows));
  CHECK_FALSE(check(long_rows + "'unterminated\n"));
  CHECK_EQ(msg, "loop:6:13(" + std::to_string(long_rows.size() + 13)
                + "): unterminated 'string'");
  // Non-ASCII UTF-8 and 0x7F must fall back to PEGTL rather than pass the fast scan.
  CHECK_FALSE(check(long_rows + "caf\xC3\xA9\n"));
  CHECK_FALSE(check(long_rows + "bad\x7F" "val\n"));

  std::istringstream stream(prefix + "1 1 1    0    0   15 o    106.8   10.4"
                            "       49.6   180.0   -0.01    0.00    0.00    0.00 \n");
  cif::pegtl::istream_input<> in(stream, 16, "loop");
  CHECK(cif::try_parse(in, &msg));
}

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
