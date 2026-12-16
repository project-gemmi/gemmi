// Parent checks from _item_linked (Ddl::check_parents()).

#include "doctest.h"

#include <algorithm>
#include <stdexcept>
#include <unordered_set>
#include <string>
#include <vector>
#include <gemmi/ddl.hpp>
#include <gemmi/read_cif.hpp>

namespace cif = gemmi::cif;

namespace {

const char* item_linked_dictionary = R"(data_item_linked_test
save__c.id
_item.name '_c.id'
loop_
_item_linked.child_name
_item_linked.parent_name
'_c.id'   '_p.id'
'_d.id'   '_p.id'
'_e.code' '_q.code'
save_
)";

struct LinkedDdl {
  cif::Ddl ddl;
  std::vector<std::string> messages;

  explicit LinkedDdl(const char* dictionary = item_linked_dictionary) {
    ddl.logger.callback = [this](const std::string& msg) { messages.push_back(msg); };
    ddl.print_unknown_tags = false;
    ddl.use_regex = false;
    ddl.use_mandatory = false;
    ddl.use_unique_keys = false;
    ddl.use_parents = true;
    ddl.read_ddl(cif::read_string(dictionary));
  }
};

std::vector<std::string> item_linked_messages(const cif::Document& doc) {
  LinkedDdl d;
  CHECK(d.messages.empty());
  d.ddl.validate_cif(doc);
  // the order of _item_linked messages follows hashing of tags, sort it
  std::sort(d.messages.begin(), d.messages.end());
  return d.messages;
}

std::vector<std::string> item_linked_messages(const std::string& text) {
  return item_linked_messages(cif::read_string(text));
}

}  // anonymous namespace

TEST_CASE("_item_linked: values compared as as_string(), nulls skipped") {
  CHECK(item_linked_messages(R"(data_b
loop_ _p.id A 'B' "C"
;D
;
 'E E' ? .
loop_ _c.id 'A' B C D "E E" ? . A A)").empty());
  // a CRLF text field gives the same as_string()
  cif::Document doc = cif::read_string("data_b loop_ _p.id x y loop_ _c.id y x");
  doc.blocks[0].find_loop("_p.id")[0] = ";x\r\n;";
  CHECK(item_linked_messages(doc).empty());
  // empty strings
  CHECK(item_linked_messages("data_b loop_ _p.id '' z loop_ _c.id \"\" z").empty());
  CHECK(item_linked_messages("data_b loop_ _p.id z\n;\n;\nloop_ _c.id '' z").empty());
  // null parents are not empty strings
  CHECK(item_linked_messages("data_b loop_ _p.id ? . 1 loop_ _c.id 1 '' 1") ==
        std::vector<std::string>{
          "[b] 1 missing parent(s) of _c.id in _p.id, first one: "});
  // quoted '?' and '.' are not null; unquoted parents ? and . are skipped
  CHECK(item_linked_messages("data_b loop_ _p.id ? . 1 loop_ _c.id 1 '?' 1 \".\"") ==
        std::vector<std::string>{
          "[b] 2 missing parent(s) of _c.id in _p.id, first one: ?"});
}

TEST_CASE("_item_linked: count of all occurrences and the first spelling") {
  CHECK(item_linked_messages(R"(data_b
loop_ _p.id 1 2 3 3 3
loop_ _c.id 1 1 'x y' 'x y' 2 'x y' 7 7 1 ? 7
_d.id 'z'
)") == std::vector<std::string>{
          "[b] 1 missing parent(s) of _d.id in _p.id, first one: z",
          "[b] 6 missing parent(s) of _c.id in _p.id, first one: x y"});
  // a single (non-loop) parent value
  CHECK(item_linked_messages("data_b _p.id 'one' loop_ _c.id one two two one\n;two\n;") ==
        std::vector<std::string>{
          "[b] 3 missing parent(s) of _c.id in _p.id, first one: two"});
  // runs of equal values; a run of the same size but different values
  CHECK(item_linked_messages("data_b loop_ _p.id aa bb loop_ _c.id aa aa cc cc aa bb dd") ==
        std::vector<std::string>{
          "[b] 3 missing parent(s) of _c.id in _p.id, first one: cc"});
}

TEST_CASE("_item_linked: absent parent tag and null pairs") {
  CHECK(item_linked_messages("data_b _c.id 5 _e.code ?") ==
        std::vector<std::string>{"[b] parent tag of _c.id is absent: _p.id"});
  CHECK(item_linked_messages("data_b _p.id ? _c.id 5") ==
        std::vector<std::string>{"[b] parent tag of _c.id is absent: _p.id"});
}

TEST_CASE("_item_linked: dictionary extension") {
  LinkedDdl d;
  d.ddl.read_ddl(cif::read_string(R"(data_extension
save__f.id
_item.name '_f.id'
loop_
_item_linked.child_name
_item_linked.parent_name
'_f.id' '_p.id'
'_c.id' '_x.id'
save_
)"));
  CHECK(d.messages == std::vector<std::string>{
          "Bad DDL2: different parents for _c.id: _p.id and _x.id"});
  d.messages.clear();
  d.ddl.validate_cif(cif::read_string("data_b loop_ _p.id 1 loop_ _c.id 1 2 _f.id 3"));
  std::sort(d.messages.begin(), d.messages.end());
  CHECK(d.messages == std::vector<std::string>{
          "[b] 1 missing parent(s) of _c.id in _p.id, first one: 2",
          "[b] 1 missing parent(s) of _f.id in _p.id, first one: 3"});
}

TEST_CASE("_item_linked: parent keys survive index growth") {
  std::string parents, children;
  for (int i = 0; i < 64; ++i) {
    const std::string key = std::to_string(i);
    parents += " '" + key + "'";
    children += " " + key;
  }
  CHECK(item_linked_messages("data_b loop_ _q.code" + parents +
                             " loop_ _e.code" + children + " missing missing") ==
        std::vector<std::string>{
          "[b] 2 missing parent(s) of _e.code in _q.code, first one: missing"});
}

TEST_CASE("_item_linked: validation can be retried after a logger exception") {
  cif::Document doc =
      cif::read_string("data_b loop_ _p.id 1 2 loop_ _c.id 2 3 loop_ _d.id 2 3");
  LinkedDdl d;
  d.ddl.logger.callback = [&](const std::string& msg) {
    d.messages.push_back(msg);
    throw std::runtime_error(msg);
  };
  CHECK_THROWS_AS(d.ddl.validate_cif(doc), std::runtime_error);
  REQUIRE(d.messages.size() == 1);
  CHECK(d.messages[0].find("[b] 1 missing parent(s) of _") == 0);
  d.ddl.logger.callback = [&](const std::string& msg) { d.messages.push_back(msg); };
  d.messages.clear();
  d.ddl.validate_cif(doc);
  std::sort(d.messages.begin(), d.messages.end());
  CHECK(d.messages == item_linked_messages(doc));
}

TEST_CASE("_item_linked: parent values are not reused after a message") {
  const auto input = cif::read_string(R"(data_b
loop_ _p.id 1 2
loop_ _r.id 7 8
loop_ _a.id 1 2
loop_ _b.id 1 2
loop_ _c.id 1 2
loop_ _d.id 1 2)");
  // Assign roles in the same unordered-set traversal order as check_parents().
  std::unordered_set<std::string> present;
  for (const cif::Item& item : input.blocks[0].items)
    present.insert(item.loop.tags[0]);
  std::vector<std::string> children;
  for (const std::string& tag : present)
    if (tag != "_p.id" && tag != "_r.id")
      children.push_back(tag);
  REQUIRE(children.size() == 4);
  const std::string& trigger = children[2];
  const std::string& last = children[3];

  for (bool absent_parent : {false, true}) {
    CAPTURE(absent_parent);
    const char* parents[] = {"_p.id", "_r.id", absent_parent ? "_q.id" : "_p.id", "_p.id"};
    std::string dictionary = "data_reuse_test\nsave_link\n_item.name '_a.id'\n"
                             "loop_ _item_linked.child_name _item_linked.parent_name\n";
    for (size_t i = 0; i != children.size(); ++i)
      dictionary += "'" + children[i] + "' '" + parents[i] + "'\n";
    dictionary += "save_\n";

    for (bool replace_values : {false, true}) {
      CAPTURE(replace_values);
      cif::Document doc = input;
      cif::Block& block = doc.blocks[0];
      block.find_loop(children[1]).get_loop()->values = {"7", "8"};
      block.find_loop(trigger)[0] = "3";
      LinkedDdl d(dictionary.c_str());
      d.ddl.logger.callback = [&](const std::string& msg) {
        if (d.messages.empty()) {
          auto& values = block.find_loop("_p.id").get_loop()->values;
          if (replace_values)
            values = std::vector<std::string>{"0", "0"};
          else
            std::swap(values[0], values[1]);
        }
        d.messages.push_back(msg);
      };
      std::vector<std::string> expected{absent_parent
          ? "[b] parent tag of " + trigger + " is absent: _q.id"
          : "[b] 1 missing parent(s) of " + trigger + " in _p.id, first one: 3"};
      if (replace_values)
        expected.push_back("[b] 2 missing parent(s) of " + last + " in _p.id, first one: 1");
      d.ddl.validate_cif(doc);
      CHECK(d.messages == expected);
    }
  }
}
