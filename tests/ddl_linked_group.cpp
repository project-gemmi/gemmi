// Parent checks from _pdbx_item_linked_group_list (Ddl::check_parent_link()).

#include "doctest.h"

#include <functional>
#include <stdexcept>
#include <string>
#include <vector>
#include <gemmi/ddl.hpp>
#include <gemmi/read_cif.hpp>

namespace cif = gemmi::cif;

namespace {

const char* linked_group_dictionary = R"(data_linked_group_test
loop_
_pdbx_item_linked_group_list.child_category_id
_pdbx_item_linked_group_list.link_group_id
_pdbx_item_linked_group_list.child_name
_pdbx_item_linked_group_list.parent_name
c 1 '_c.a' '_p.a'
c 1 '_c.b' '_p.b'
c 2 '_c.x' '_q.x'
d 1 '_d.a' '_p.a'
d 1 '_d.b' '_p.b'
)";

using OnMessage = std::function<void(cif::Document&, std::vector<std::string>&)>;

std::vector<std::string> linked_group_messages(cif::Document& doc, const OnMessage& on_message,
                                               const char* extension = nullptr) {
  std::vector<std::string> messages;
  cif::Ddl ddl;
  ddl.logger.callback = [&](const std::string& msg) {
    if (on_message)
      on_message(doc, messages);
    messages.push_back(msg);
  };
  ddl.print_unknown_tags = false;
  ddl.use_regex = false;
  ddl.use_mandatory = false;
  ddl.use_unique_keys = false;
  ddl.use_parents = true;
  ddl.read_ddl(cif::read_string(linked_group_dictionary));
  if (extension)
    ddl.read_ddl(cif::read_string(extension));
  CHECK(messages.empty());
  ddl.validate_cif(doc);
  return messages;
}

void add_rows(cif::Document& doc, const char* tag, size_t n, bool nulls) {
  if (cif::Loop* loop = doc.blocks[0].find_loop(tag).get_loop())
    for (size_t i = 0; i != n; ++i)
      for (size_t k = 0; k != loop->width(); ++k)
        loop->values.push_back(nulls ? "?" : "pad" + std::to_string(i));
}

// Checks the messages for doc and for two copies with more rows that do not
// change the result: parent rows that match nothing (so that a child table is
// smaller than its parent table) and all-null child rows (so that it is not).
void check_messages(const cif::Document& doc, const std::vector<std::string>& expected,
                    const OnMessage& on_message = nullptr, const char* extension = nullptr) {
  for (int variant = 0; variant != 3; ++variant) {
    CAPTURE(variant);
    cif::Document copy = doc;
    size_t n = 1;
    for (const cif::Item& item : copy.blocks[0].items)
      if (item.type == cif::ItemType::Loop)
        n += item.loop.length();
    if (variant == 1) {
      add_rows(copy, "_p.a", n, false);
      add_rows(copy, "_q.x", n, false);
    } else if (variant == 2) {
      add_rows(copy, "_c.a", n, true);
      add_rows(copy, "_d.a", n, true);
    }
    CHECK(linked_group_messages(copy, on_message, extension) == expected);
  }
}

void check_messages(const std::string& text, const std::vector<std::string>& expected) {
  check_messages(cif::read_string(text), expected);
}

std::string miss(const char* group, const char* child, const char* parent,
                 size_t count, const std::string& first) {
  return "[b] " + std::to_string(count) + " missing parent(s) in item-linked-group " +
         group + ":\n  child:  " + child + "\n  parent: " + parent +
         "\n  1st miss: " + first;
}

void set_values(cif::Document& doc, const char* tag, const std::vector<std::string>& values) {
  cif::Loop* loop = doc.blocks[0].find_loop(tag).get_loop();
  REQUIRE(loop != nullptr);
  loop->values = values;
}

}  // anonymous namespace

TEST_CASE("linked groups: nulls, quotes, duplicates, first spelling") {
  check_messages(R"(data_b
loop_ _p.a _p.b
1 A
1 B
2 'A'
? C
loop_ _c.a _c.b
1 A
'1' "A"
1 B
2 A
. C
'?' C
? .
3 A
3 A
1 ?
)", {miss("c 1", "_c.a+b", "_p.a+b", 4, "'?'+C")});
  // single-row tables
  check_messages("data_b loop_ _p.a _p.b 1 A _c.a 1 _c.b Z",
                 {miss("c 1", "_c.a+b", "_p.a+b", 1, "1+Z")});
  check_messages("data_b _p.a 1 _p.b Z loop_ _c.a _c.b 1 Z 1 Z . Z",
                 {miss("c 1", "_c.a+b", "_p.a+b", 1, ".+Z")});
  // an empty value is not null
  check_messages("data_b loop_ _p.a _p.b '' ? loop_ _c.a _c.b \"\" . ? ''",
                 {miss("c 1", "_c.a+b", "_p.a+b", 1, "?+''")});
}

TEST_CASE("linked groups: messages in dictionary order") {
  cif::Document doc = cif::read_string(R"(data_b
loop_ _d.a _d.b _d.x 5 X 7
loop_ _p.a _p.b 1 A
loop_ _c.a _c.b _c.x 1 A 7 2 B 7)");
  const char* extension = R"(data_extension
loop_
_pdbx_item_linked_group_list.child_category_id
_pdbx_item_linked_group_list.link_group_id
_pdbx_item_linked_group_list.child_name
_pdbx_item_linked_group_list.parent_name
d 2 '_d.x' '_q.x'
c 3 '_c.a' '_p.a'
)";
  check_messages(doc, {
          miss("c 1", "_c.a+b", "_p.a+b", 1, "2+B"),
          "[b] missing _q.x\n  parent of _c.x",
          miss("d 1", "_d.a+b", "_p.a+b", 1, "5+X"),
          "[b] missing _q.x\n  parent of _d.x",
          miss("c 3", "_c.a", "_p.a", 1, "2")}, nullptr, extension);
}

TEST_CASE("linked groups: '\\v' in a value, rows compared as joined strings") {
  // ("a\vb", "c") and ("a", "b\vc") are equal in row_as_string()
  cif::Document doc = cif::read_string(
      "data_b loop_ _p.a _p.b 1 A pa pb loop_ _c.a _c.b 1 A ca cb ca cb 2 B");
  set_values(doc, "_p.a", {"1", "A", "a\vb", "c"});
  set_values(doc, "_c.a", {"1", "A", "a", "b\vc", "a", "b\vc", "2", "B"});
  check_messages(doc, {miss("c 1", "_c.a+b", "_p.a+b", 1, "2+B")});
  // Forward lookup falls back after it has already found a missing child.
  set_values(doc, "_p.a", {"1", "A", "2", "B"});
  set_values(doc, "_c.a", {"9", "Z", "a\vb", "c"});
  check_messages(doc, {miss("c 1", "_c.a+b", "_p.a+b", 2, "9+Z")});
  // with a '\v' in the table, null is still not an empty string
  set_values(doc, "_p.a", {"1", "A", "a\vb", "c", "", "x"});
  set_values(doc, "_c.a", {"1", "A", ".", "x", "", "x", "?", "x", "a", "b\vc"});
  check_messages(doc, {miss("c 1", "_c.a+b", "_p.a+b", 2, ".+x")});
}

TEST_CASE("linked groups: data changed by the logger callback is used in later checks") {
  cif::Document doc = cif::read_string(R"(data_b
loop_ _p.a _p.b 1 A 2 B
loop_ _c.a _c.b 1 A 3 C
loop_ _d.a _d.b 1 A 3 C)");
  check_messages(doc, {miss("c 1", "_c.a+b", "_p.a+b", 1, "3+C"),
                       miss("d 1", "_d.a+b", "_p.a+b", 2, "1+A")},
                 [](cif::Document& d, std::vector<std::string>& messages) {
    if (messages.empty())  // after the first message, no parent matches
      set_values(d, "_p.a", {"0", "0"});
  });
  const OnMessage throwing = [](cif::Document&, std::vector<std::string>&) {
    throw std::runtime_error("stop");
  };
  CHECK_THROWS_AS(linked_group_messages(doc, throwing), std::runtime_error);
}

TEST_CASE("linked groups: keys survive index growth") {
  std::string rows;
  for (int i = 0; i < 64; ++i)
    rows += "\n1 " + std::to_string(i);
  check_messages("data_b\nloop_ _p.a _p.b\n1 0" + rows +
                 "\nloop_ _c.a _c.b" + rows + "\n2 missing\n2 missing",
                 {miss("c 1", "_c.a+b", "_p.a+b", 2, "2+missing")});
}

TEST_CASE("linked groups: runs of equal child and parent rows") {
  // Rows that repeat the previous raw values have the previous result:
  // repeated misses are counted, repeated all-null rows are skipped, and
  // a row that repeats only the first column is a different row.
  check_messages(R"(data_b
loop_ _p.a _p.b 1 A 1 B 2 A 2 A
loop_ _c.a _c.b
1 A
3 C
3 C
? .
? .
1 B
3 C
'1' B
1 'C'
1 'C'
2 A
2 Z
2 A
)", {miss("c 1", "_c.a+b", "_p.a+b", 6, "3+C")});
}
