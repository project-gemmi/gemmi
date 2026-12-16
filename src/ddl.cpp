// Copyright Global Phasing Ltd.

#include "gemmi/ddl.hpp"
#include "gemmi/numb.hpp"  // for as_number
#include <cstdint>   // for uint32_t, uint64_t
#include <cmath>      // for INFINITY
#include <algorithm>  // for find
#include <functional> // for hash
#include <utility>    // for pair

namespace gemmi { namespace cif {

namespace {

std::string br(const cif::Block& block) {
  return "[" + block.name + "] ";
}

enum class Trinary : char { Unset, Yes, No };

// Returns after-dot position if all tags have the same category, otherwise 0.
size_t common_category(const std::vector<std::string>& v) {
  if (v.empty())
    return 0;
  size_t dot = v[0].find('.');
  if (dot == std::string::npos)
    return 0;
  for (size_t i = 1; i < v.size(); ++i)
    if (v[i].compare(0, dot+1, v[0], 0, dot+1) != 0)
      return 0;
  return dot+1;
}

std::string tags_as_str(const std::vector<std::string>& v) {
  if (v.empty())
    return "";
  std::string s = v[0];
  size_t pos = common_category(v);
  for (size_t i = 1; i < v.size(); ++i) {
    s += '+';
    s += v[i].substr(pos);
  }
  return s;
}

std::string row_as_string(cif::Table::Row row) {
  return gemmi::join_str(row, '\v', [](const std::string& v) {
      return cif::is_null(v) ? std::string(1, '\0') : cif::as_string(v);
  });
}

// For a single, unquoted canonical decimal key, exact string equality is
// equivalent to integer equality. Bound the bitmap relative to the row count
// and retry the ordinary check if any value lies outside that domain.
bool check_dense_unique_key(const cif::Loop& loop, size_t column,
                            size_t& first_duplicate, int& duplicates) {
  const size_t max_domain = size_t(1) << 28;
  const size_t domain = 4 * std::min(loop.length(), max_domain / 4);
  std::vector<uint64_t> seen;
  int count = 0;
  size_t first = 0;
  for (size_t row = 0; row < loop.values.size(); row += loop.width()) {
    const std::string& value = loop.values[row + column];
    if (value.empty() || value.size() > 9 || (value.size() > 1 && value[0] == '0'))
      return false;
    uint32_t number = 0;
    for (char c : value) {
      if (!gemmi::is_digit(c))
        return false;
      number = number * 10 + (c - '0');
    }
    if (number >= domain)
      return false;
    if (seen.empty())
      seen.resize((domain + 63) / 64);
    uint64_t& word = seen[number / 64];
    uint64_t bit = uint64_t(1) << (number % 64);
    if ((word & bit) && count++ == 0)
      first = row;
    word |= bit;
  }
  first_duplicate = first;
  duplicates = count;
  return true;
}

bool value_in_enumeration(const std::string& raw,
                          const std::vector<std::string>& allowed, bool ignore_case = false) {
  auto contains = [&](const std::string& value) {
    return gemmi::in_vector(value, allowed) ||
           (ignore_case && gemmi::in_vector_f([&](const std::string& item) {
              return item.size() == value.size() &&
                     std::equal(item.begin(), item.end(), value.begin(), gemmi::isame);
            }, allowed));
  };
  if (!raw.empty() && (raw[0] == '"' || raw[0] == '\'' || raw[0] == ';'))
    return contains(cif::as_string(raw));
  return contains(raw);  // the caller already skipped bare nulls
}

// Two or three signed canonical decimal fields can fit in one integer key.
// Each field has a fixed width. Lexical variants use the joined-string path.
bool append_integer_key(const std::string& value, unsigned bits, uint64_t& key) {
  const bool negative = !value.empty() && value[0] == '-';
  size_t i = negative ? 1 : 0;
  if (i == value.size() ||
      (value[i] == '0' && (negative || i + 1 != value.size())))
    return false;
  const uint64_t limit = uint64_t(1) << (bits - 1);
  uint64_t number = 0;
  for (; i != value.size(); ++i) {
    if (!gemmi::is_digit(value[i]))
      return false;
    number = number * 10 + (value[i] - '0');
    if (number >= limit + negative)
      return false;
  }
  key = (key << bits) | (2 * number - negative);
  return true;
}

bool check_integer_tuple_keys(const cif::Loop& loop, const std::vector<int>& columns,
                              size_t& first_duplicate, int& duplicates) {
  if (columns.size() < 2 || columns.size() > 3)
    return false;
  const unsigned bits = 64 / columns.size();
  std::unordered_set<uint64_t> seen;
  int count = 0;
  size_t first = 0;
  for (size_t row = 0; row < loop.values.size(); row += loop.width()) {
    uint64_t key = 0;
    for (int column : columns)
      if (!append_integer_key(loop.values[row + column], bits, key))
        return false;
    if (!seen.insert(key).second && count++ == 0)
      first = row;
  }
  first_duplicate = first;
  duplicates = count;
  return true;
}

class Ddl1Rules {
public:
  Ddl1Rules(cif::Block& b) {
    if (const std::string* list = b.find_value("_list")) {
      if (*list == "yes")
        is_list_ = Trinary::Yes;
      else if (*list == "no")
        is_list_ = Trinary::No;
    }
    if (const std::string* type = b.find_value("_type"))
      if (*type == "numb")
        numb_only_ = true;
    /*
    // Hypothetically, _type_conditions could be a list, but it never is.
    // It is commented out b/c we don't check esd/su - should we?
    const std::string* conditions = b.find_value("_type_conditions");
    if (conditions)
      has_su_ = (*conditions == "esd" || *conditions == "su");
    */
    const std::string* range = b.find_value("_enumeration_range");
    if (range) {
      size_t colon_pos = range->find(':');
      if (colon_pos != std::string::npos) {
        std::string low = range->substr(0, colon_pos);
        std::string high = range->substr(colon_pos+1);
        range_low_ = low.empty() ? -INFINITY : cif::as_number(low);
        range_high_ = high.empty() ? INFINITY : cif::as_number(high);
        has_range_ = true;
      }
    }
    for (const std::string& e : b.find_values("_enumeration"))
      enumeration_.emplace_back(cif::as_string(e));
  }

  // takes raw value
  bool validate_value(const std::string& value, std::string* msg) const {
    if (cif::is_null(value))
      return true;

    double x = 0;
    if (numb_only_ || has_range_)
      x = cif::as_number(value);

    if (numb_only_ && std::isnan(x)) {
      if (msg)
        *msg = "expected number, got: " + value;
      return false;
    }

    if (has_range_ && (x < range_low_ || x > range_high_)) {
      if (msg)
        *msg = "value out of expected range: " + value;
      return false;
    }

    if (!enumeration_.empty()) {
      if (!value_in_enumeration(value, enumeration_)) {
        if (msg) {
          *msg = value + " is not one of the allowed values:";
          for (const std::string& e : enumeration_)
            *msg += "\n  " + e;
        }
        return false;
      }
    }
    return true;
  }

  Trinary is_list() const { return is_list_; }

private:
  Trinary is_list_ = Trinary::Unset; // _list yes
  bool has_range_ = false;
  bool numb_only_ = false;
  double range_low_;
  double range_high_;
  std::vector<std::string> enumeration_;
  // type_construct regex - it is rarely used, ignore for now
  // type_conditions seq - seems to be never used, ignore it
  // For now we don't check at all relational attributes, i.e.
  // _category, _list_* and _related_*
};


// Short plain decimals are always representable in the range of double.
// Leave exponents, standard uncertainties and unusual forms to as_number().
bool simple_decimal(const std::string& s) {
  if (s.empty() || s.size() > 300)
    return false;
  size_t i = (s[0] == '+' || s[0] == '-');
  size_t start = i;
  while (i < s.size() && gemmi::is_digit(s[i]))
    ++i;
  if (i < s.size() && s[i] == '.') {
    ++i;
    ++start;
    while (i < s.size() && gemmi::is_digit(s[i]))
      ++i;
  }
  return i == s.size() && i > start;
}

class Ddl2Rules {
public:
  Ddl2Rules(cif::Block& b, const Ddl* ddl, const std::string& tag) {
    std::string item_type_code = "_item_type.code";
    std::string item_range = "_item_range.";
    std::string item_enumeration_value = "_item_enumeration.value";
    if (ddl->use_deposition_checks) {
      if (b.find_value("_pdbx_item_type.code"))
        item_type_code = "_pdbx_item_type.code";
      if (b.find_values("_pdbx_item_range.minimum"))
        item_range = "_pdbx_item_range.";
      if (b.find_values("_pdbx_item_enumeration.value"))
        item_enumeration_value = "_pdbx_item_enumeration.value";
    }
    if (const std::string* code = b.find_value(item_type_code)) {
      type_code_ = cif::as_string(*code);
      is_float_ = (type_code_ == "float");
      // Preserve the legacy rule: the integer type alone never rejects a value.
      if (!is_float_ && type_code_ != "int") {
        auto it = ddl->regexes().find(type_code_);
        if (it != ddl->regexes().end())
          re_ = &it->second;
        else
          ddl->logger.mesg("Bad DDL2: ", tag, " has undefined type: ", type_code_);
      }
    }
    for (auto row : b.find(item_range, {"minimum", "maximum"}))
      range_.emplace_back(cif::as_number(row[0], -INFINITY),
                          cif::as_number(row[1], +INFINITY));
    for (const std::string& e : b.find_values(item_enumeration_value))
      enumeration_.emplace_back(cif::as_string(e));
    icase_ = (type_code_[0] == 'u');
    /* we could check for esd without value
    for (auto row : b.find("_item_related.", {"related_name", "function_code"})) {
      if (row[1] == "associated_value")
        associated_value_ = row.str(0);
    }
    */
  }

  bool has_checks() const {
    return is_float_ || re_ || !range_.empty() || !enumeration_.empty();
  }

  bool has_regex() const { return re_ != nullptr; }

  // takes raw value
  bool validate_value(const std::string& value, std::string& msg) const {
    if (cif::is_null(value))
      return true;
    double x = 0;
    if (!range_.empty() || (is_float_ && !simple_decimal(value)))
      x = cif::as_number(value);
    if (is_float_ && std::isnan(x)) {
      msg = "expected number, got: " + value;
      return false;
    }
    if (!range_.empty()) {
      bool matches = false;
      for (const auto& r : range_)
        if (r.first == r.second ? x == r.first
                                : r.first < x && x < r.second) {
          matches = true;
          break;
        }
      if (!matches) {
        msg = "value out of expected range: " + value;
        return false;
      }
    }
    if (!enumeration_.empty() && !validate_enumeration(value, msg))
      return false;
    if (re_ && !std::regex_match(cif::as_string(value), *re_)) {
      msg = value + " does not match the " + type_code_ + " regex";
      return false;
    }
    return true;
  }

  bool validate_enumeration(const std::string& val, std::string& msg) const {
    if (value_in_enumeration(val, enumeration_, icase_))
      return true;
    msg = val + " is not one of the allowed values:";
    for (const std::string& e : enumeration_)
      msg += "\n\t" + e;
    return false;
  }

private:
  bool is_float_ = false;
  bool icase_ = false;
  std::vector<std::string> enumeration_;
  std::string type_code_;
  std::vector<std::pair<double, double>> range_;
  const std::regex* re_ = nullptr;
};

std::string major_ver(const std::string &s) {
  return s.substr(0, s.find('.'));
}

} // anonymous namespace

// check if the dictionary name/version correspond to _audit_conform_dict_*
void Ddl::check_audit_conform(const cif::Document& doc) const {
  std::string audit_conform = "_audit_conform.";
  if (major_version == 1)
    audit_conform.back() = '_';  // for _audit_conform_dict_version, etc
  for (const cif::Block& b : doc.blocks) {
    const std::string* raw_name = b.find_value(audit_conform + "dict_name");
    if (!raw_name)
      continue;
    std::string name = cif::as_string(*raw_name);
    if (name != dict_name) {
      logger.note(br(b), "dictionary name mismatch: ", name, " vs ", dict_name);
    } else if (const std::string* dict_ver = b.find_value(audit_conform + "dict_version")) {
      std::string version = cif::as_string(*dict_ver);
      if (version != dict_version) {
        if (logger.threshold >= 7 || major_ver(version) != major_ver(dict_version))
          logger.note(br(b), "conforms to ", name, " ver. ", version,
                      " while DDL has ver. ", dict_version);
      }
    }
  }
}

void Ddl::check_mandatory_items(const cif::Block& b) const {
  // make a list of items in each category in the block
  std::map<std::string, std::vector<std::string>> categories;
  auto add_category = [&](const std::string& tag) {
    if (!find_rules(tag))  // ignore unknown tags
      return;
    size_t pos = tag.find('.');
    if (pos != std::string::npos)
      categories[to_lower(tag.substr(0, pos+1))].push_back(to_lower(tag.substr(pos+1)));
  };
  for (const cif::Item& item : b.items) {
    if (item.type == cif::ItemType::Pair)
      add_category(item.pair[0]);
    else if (item.type == cif::ItemType::Loop)
      for (const std::string& tag : item.loop.tags)
        add_category(tag);
  }

  // go over categories and check if nothing is missing
  for (const auto& cat : categories) {
    size_t n = cat.first.size();
    std::string cat_name = cat.first.substr(1, n-2);
    cif::Block* cat_block = find_rules(cat_name);
    if (!cat_block) { // should not happen
      warn(b, "category not in the dictionary: ", cat_name);
      continue;
    }
    // check context type
    if (use_context)
      if (const std::string* ct = cat_block->find_value("_pdbx_category_context.type"))
        logger.mesg(br(b), "category indicated as ", *ct, ": ", cat_name);
    std::vector<std::string> implicit_items;
    // check mandatory items
    for (auto i = name_index_.lower_bound(cat.first);
         i != name_index_.end() && gemmi::starts_with(i->first, cat.first);
         ++i) {
      for (auto row : i->second->find("_item.", {"name", "mandatory_code"})) {
        // mandatory_code can be one of: yes, not, implicit, implicit-ordinal
        char mc0 = row.str(1)[0];
        if (mc0 == 'y' && iequal(row.str(0), i->first) &&
            !gemmi::in_vector(i->first.substr(n), cat.second))
          warn(b, "missing mandatory tag: ", i->first);
        else if (mc0 == 'i')
          implicit_items.push_back(gemmi::to_lower(row.str(0)));
      }
    }
    // check key items
    for (const std::string& v : cat_block->find_values("_category_key.name")) {
      std::string key = gemmi::to_lower(cif::as_string(v));
      if (!gemmi::starts_with(key, cat.first))
        logger.level<3>("inconsistent dictionary: wrong _category_key for ", cat_name);
      if (!gemmi::in_vector(key.substr(n), cat.second) &&
          // check if the key item is implicit (a feature is used in mmcif_ddl.dic)
          !in_vector(key, implicit_items))
        warn(b, "missing category key: ", key);
    }
  }
}

void Ddl::check_unique_keys_in_loop(const cif::Loop& loop, const Block& block) const {
  const std::string& tag1 = loop.tags[0];
  size_t dot_pos = tag1.find('.');
  std::string cat_name = tag1.substr(1, dot_pos - 1);
  if (cif::Block* cat_block = find_rules(cat_name)) {
    std::vector<int> key_positions;
    for (const std::string& v : cat_block->find_values("_category_key.name")) {
      int key_pos = loop.find_tag(cif::as_string(v));
      if (key_pos < 0)  // missing keys are reported elsewhere
        return;
      key_positions.push_back(key_pos);
    }
    size_t dup_row = 0;
    int dup_counter = 0;
    const bool checked = key_positions.size() == 1
        ? check_dense_unique_key(loop, key_positions[0], dup_row, dup_counter)
        : check_integer_tuple_keys(loop, key_positions, dup_row, dup_counter);
    if (!checked) {
      std::unordered_set<std::string> seen_keys;
      for (size_t row_pos = 0; row_pos < loop.values.size(); row_pos += loop.width()) {
        std::string row_key;
        for (int k : key_positions) {
          row_key += cif::as_string(loop.values[row_pos + k]);
          row_key += '\1';
        }
        auto r = seen_keys.insert(row_key);
        if (!r.second) {
          dup_counter++;
          if (dup_row == 0)
            dup_row = row_pos;
        }
      }
    }
    if (dup_counter != 0) {
      warn(block, "category ", cat_name, " has ", dup_counter, " duplicated key",
           dup_counter == 1 ? ":\n  " : "s, first one:\n  ",
           gemmi::join_str(key_positions, " + ", [&](int k) {
             return gemmi::cat(loop.tags[k].substr(dot_pos+1), '=', loop.values[dup_row + k]);
           }));
    }
  }
}

void Ddl::check_parent_link(const ParentLink& link, const cif::Block& b) const {
  cif::Table child_tab = const_cast<cif::Block&>(b).find(link.child_tags);
  if (!child_tab.ok())
    return;
  cif::Table parent_tab = const_cast<cif::Block&>(b).find(link.parent_tags);
  if (!parent_tab.ok()) {
    warn(b, "missing ", tags_as_str(link.parent_tags),
         "\n  parent of ", tags_as_str(link.child_tags));
    return;
  }
  std::unordered_set<std::string> parent_hashes;
  //int dup_counter = 0;
  for (const cif::Table::Row row : parent_tab) {
    parent_hashes.insert(row_as_string(row));
    /* apparently parent group doesn't need to be unique
    auto ret = parent_hashes.insert(row_as_string(row));
    if (!ret.second) {
      ++dup_counter;
      if (dup_counter < 2)
        warn(b, "duplicated parent group ", tags_as_str(link.parent_tags), ":\n  ",
             gemmi::join_str(row, '+'));
    }
    */
  }
  int miss_counter = 0;
  std::string first_miss;
  for (const cif::Table::Row row : child_tab) {
    if (std::all_of(row.begin(), row.end(), cif::is_null))
      continue;
    if (parent_hashes.count(row_as_string(row)) == 0) {
      if (miss_counter == 0)
        first_miss = gemmi::join_str(row, '+');
      ++miss_counter;
    }
  }
  if (miss_counter != 0)
    warn(b, miss_counter, " missing parent(s) in item-linked-group ", link.group,
         ":\n  child:  ", tags_as_str(link.child_tags),
         "\n  parent: ", tags_as_str(link.parent_tags),
         "\n  1st miss: ", first_miss);
}

void Ddl::check_parents(const cif::Block& b) const {
  std::unordered_set<std::string> present;
  for (const cif::Item& item : b.items) {
    if (item.type == cif::ItemType::Pair) {
      if (!cif::is_null(item.pair[1]))
        present.insert(item.pair[0]);
    } else if (item.type == cif::ItemType::Loop) {
      for (const std::string& tag : item.loop.tags)
        present.insert(tag);
    }
  }
  for (const std::string& child_tag : present) {
    std::string first_missing;
    auto it = item_parents_.find(child_tag);
    if (it != item_parents_.end()) {
      const std::string& parent_tag = it->second;
      if (present.count(parent_tag) == 0) {
        warn(b, "parent tag of ", child_tag, " is absent: ", parent_tag);
      } else {
        std::unordered_set<std::string> parent_hashes;
        for (const std::string& parent : const_cast<cif::Block&>(b).find_values(parent_tag))
          if (!cif::is_null(parent))
            parent_hashes.insert(cif::as_string(parent));
        int missing_counter = 0;
        for (const std::string& child : const_cast<cif::Block&>(b).find_values(child_tag))
          if (!cif::is_null(child) && parent_hashes.count(cif::as_string(child)) == 0)
            if (missing_counter++ == 0)
              first_missing = cif::as_string(child);
        if (missing_counter != 0)
          warn(b, missing_counter, " missing parent(s) of ", child_tag,
               " in ", parent_tag, ", first one: ", first_missing);
      }
    }
  }
  for (const ParentLink& link : parents_)
    if (present.find(link.child_tags[0]) != present.end())
      check_parent_link(link, b);
}

void Ddl::read_ddl1_block(cif::Block& block) {
  for (std::string& name : block.find_values("_name"))
    name_index_.emplace(to_lower(cif::as_string(name)), &block);
  if (block.name == "on_this_dictionary") {
    const std::string* dic_name = block.find_value("_dictionary_name");
    if (dic_name)
      dict_name = cif::as_string(*dic_name);
    const std::string* dic_ver = block.find_value("_dictionary_version");
    if (dic_ver)
      dict_version = cif::as_string(*dic_ver);
  }
}

void Ddl::read_ddl2_block(cif::Block& block) {
  for (cif::Item& item : block.items) {
    if (item.type == cif::ItemType::Frame) {
      for (const char* tag : {"_item.name", "_category.id"}) {
        if (cif::Column col = item.frame.find_values(tag)) {
          for (const std::string& name : col)
            name_index_.emplace(to_lower(cif::as_string(name)), &item.frame);
          break;
        }
      }
    } else if (item.type == cif::ItemType::Pair) {
      if (item.pair[0] == "_dictionary.title")
        dict_name = item.pair[1];
      else if (item.pair[0] == "_dictionary.version")
        dict_version = item.pair[1];
    }
  }

  if (use_regex)
    for (auto row : block.find("_item_type_list.", {"code", "construct"})) {
      try {
        std::string re_str = row.str(1);
        // mmcif_pdbx_v50.dic uses custom flavour of regex:
        // character classes have unescaped \, but recognize \n, \t, etc.
        // Here is a quick fix:
        gemmi::replace_all(re_str, "/\\{}", "/\\\\{}");
        // in binary, \<newline> is apparently meant to be ignored
        gemmi::replace_all(re_str, "\\\n", "");
        gemmi::replace_all(re_str, "\\\r\n", "");
        auto flag = std::regex::awk | std::regex::optimize;
        regexes_.emplace(row.str(0), std::regex(re_str, flag));
      } catch (const std::regex_error& e) {
        logger.mesg("Bad DDL2: can't parse regex for '", row[0], "': ", e.what());
        // add an always-matching placeholder to avoid errors later
        regexes_.emplace(row.str(0), std::regex(".*"));
      }
    }

  if (use_parents) {
    // read child-parent relations from _pdbx_item_linked_group_list
    cif::Table tab = block.find("_pdbx_item_linked_group_list.",
                                {"child_category_id", "link_group_id",
                                 "child_name", "parent_name"});
    ParentLink* it = nullptr;
    for (cif::Table::Row row : tab) {
      std::string group = row.str(0);
      group += ' ';
      group += row[1];
      // here we assume the table is ordered
      if (!it || group != it->group) {
        parents_.emplace_back();
        it = &parents_.back();
        it->group = group;
      }
      it->child_tags.push_back(row.str(2));
      it->parent_tags.push_back(row.str(3));
    }

    // sanity check
    for (ParentLink& link : parents_) {
      bool ok = true;
      if (common_category(link.child_tags) == 0) {
        logger.mesg("Bad DDL2: linked group [", link.group,
                    "] has children in different categories");
        ok = false;
      }
      if (common_category(link.parent_tags) == 0) {
        logger.mesg("Bad DDL2: linked group [", link.group,
                    "] has parents in different categories");
        ok = false;
      }
      if (!ok) {
        // the simplest fix: leave only the first relation
        link.child_tags.resize(1);
        link.parent_tags.resize(1);
      }
    }
  }

  if (use_parents)
    // check child-parent relations from _item_linked
    for (cif::Item& item : block.items) {
      if (item.type == cif::ItemType::Frame)
        for (auto row : item.frame.find("_item_linked.", {"child_name", "parent_name"})) {
          std::string child_name = row.str(0);
          std::string parent_name = row.str(1);
          auto it = item_parents_.find(child_name);
          if (it == item_parents_.end())
            item_parents_.emplace(child_name, parent_name);
          else if (it->second != parent_name)
            logger.mesg("Bad DDL2: different parents for ", child_name, ": ",
                        it->second, " and ", parent_name);
        }
    }
}

static const char* wrong_ddl2_context(const cif::Block& dict_block) {
  const std::string* context = dict_block.find_value("_pdbx_item_context.type");
  if (context && *context == "WWPDB_LOCAL")
    return " is for pdb internal use";
  if (context && *context == "WWPDB_DEPRECATED")
    return " is deprecated";
  return nullptr;
}

bool Ddl::validate_cif(const cif::Document& doc) const {
  bool ok = true;
  for (const cif::Block& b : doc.blocks)
    if (!validate_block(b, doc.source))
      ok = false;
  return ok;
}

bool Ddl::validate_block(const cif::Block& b, const std::string& source) const {
  bool ok = true;
  std::string msg;
  auto err = [&](const cif::Item& item, const std::string& s) {
    ok = false;
    logger.level<3>(source, ':', item.line_number, " [", b.name, "] ", s);
  };
  for (const cif::Item& item : b.items) {
    if (item.type == cif::ItemType::Pair) {
      const std::string& tag = item.pair[0];
      cif::Block* dict_block = find_rules(tag);
      if (!dict_block) {
        if (print_unknown_tags)
          warn(b, "unknown tag ", tag);
        continue;
      }
      // validate pair
      if (major_version == 1) {
        Ddl1Rules rules(*dict_block);
        if (rules.is_list() == Trinary::Yes)
          err(item, tag + " must be a list");
        if (!rules.validate_value(item.pair[1], &msg))
          err(item, msg);
      } else {
        if (use_context)
          if (const char* bad_ctx = wrong_ddl2_context(*dict_block))
            err(item, tag + bad_ctx);
        Ddl2Rules rules(*dict_block, this, tag);
        if (!rules.validate_value(item.pair[1], msg))
          err(item, msg);
      }
    } else if (item.type == cif::ItemType::Loop) {
      const size_t ncol = item.loop.tags.size();
      for (size_t i = 0; i != ncol; i++) {
        const std::string& tag = item.loop.tags[i];
        cif::Block* dict_block = find_rules(tag);
        if (!dict_block) {
          if (print_unknown_tags)
            warn(b, "unknown tag ", tag);
          continue;
        }
        // validate column in loop
        if (major_version == 1) {
          Ddl1Rules rules(*dict_block);
          if (rules.is_list() == Trinary::No)
            err(item, tag + " in list");
          for (size_t j = i; j < item.loop.values.size(); j += ncol)
            if (!rules.validate_value(item.loop.values[j], &msg)) {
              err(item, cat(tag, ": ", msg));
              break; // stop after first error to avoid clutter
            }
        } else {
          if (use_context)
            if (const char* bad_ctx = wrong_ddl2_context(*dict_block))
              err(item, tag + bad_ctx);
          Ddl2Rules rules(*dict_block, this, tag);
          if (!rules.has_checks())
            continue;
          // Repeated codes need not be adjacent. Borrow values only until
          // the first error, when the logger may change the loop.
          const std::string* valid[256] = {};
          for (size_t j = i; j < item.loop.values.size(); j += ncol) {
            const std::string& value = item.loop.values[j];
            size_t slot = rules.has_regex() ? std::hash<std::string>{}(value) % 256 : 0;
            if (valid[slot] && *valid[slot] == value)
              continue;
            if (!rules.validate_value(value, msg)) {
              err(item, cat(tag, ": ", msg));
              break; // stop after first error to avoid clutter
            }
            valid[slot] = &value;
          }
        }
      }
    } else if (item.type == cif::ItemType::Frame) {
      validate_block(item.frame, source);
    }
  }

  if (major_version == 2) {
    if (use_mandatory)
      check_mandatory_items(b);
    if (use_unique_keys) {
      for (const cif::Item& item : b.items)
        if (item.type == cif::ItemType::Loop)
          check_unique_keys_in_loop(item.loop, b);
    }
    if (use_parents)
      check_parents(b);
  }

  return ok;
}

void Ddl::read_ddl(cif::Document&& doc) {
  ddl_docs_.emplace_back(new cif::Document(std::move(doc)));
  cif::Document& ddl_doc = *ddl_docs_.back();
  // perhaps we should check the content instead
  if (major_version == 0)
    major_version = (ddl_doc.blocks.size() > 1 ? 1 : 2);

  for (cif::Block& b : ddl_doc.blocks)
    if (major_version == 1)
      read_ddl1_block(b);
    else
      read_ddl2_block(b);
}

}} // namespace gemmi::cif
