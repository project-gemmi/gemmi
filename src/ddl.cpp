// Copyright Global Phasing Ltd.

#include "gemmi/ddl.hpp"
#include "gemmi/numb.hpp"  // for is_numb
#include <cmath>      // for INFINITY
#include <algorithm>  // for find
#include <utility>    // for pair
#include <cstdint>    // for SIZE_MAX
#include <unordered_set>

namespace gemmi { namespace cif {

namespace {

std::string br(const cif::Block& block) {
  return "[" + block.name + "] ";
}

enum class Trinary : char { Unset, Yes, No };

bool is_integer(const std::string& s) {
  auto b = s.begin() + (s[0] == '+' || s[0] == '-' ? 1 : 0);
  return b != s.end() && std::all_of(b, s.end(), gemmi::is_digit);
}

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

    if (numb_only_ && !cif::is_numb(value)) {
      if (msg)
        *msg = "expected number, got: " + value;
      return false;
    }

    if (has_range_) {
      const double x = cif::as_number(value);
      if (x < range_low_ || x > range_high_) {
        if (msg)
          *msg = "value out of expected range: " + value;
        return false;
      }
    }

    if (!enumeration_.empty()) {
      std::string v = cif::as_string(value);
      if (!gemmi::in_vector(v, enumeration_)) {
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


class Ddl2Rules {
public:
  enum class Type : char { Unset, Int, Float };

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
      if (type_code_ == "float") {
        type_ = Type::Float;
      } else if (type_code_ == "int") {
        type_ = Type::Int;
      } else {  // to make it faster, we don't use regex for int and float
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

  // takes raw value
  bool validate_value(const std::string& value, std::string* msg) const {
    if (cif::is_null(value))
      return true;
    // int and float have hard-coded checks to avoid more expensive regex checks
    if (type_ == Type::Float && !cif::is_numb(value)) {
      if (msg)
        *msg = "expected number, got: " + value;
      return false;
    }
    if (type_ == Type::Int && !is_integer(value)) {
      if (msg)
        *msg = "expected integer, got: " + value;
    }
    if (!range_.empty()) {
      const double x = cif::as_number(value);
      bool matches = false;
      for (const auto& r : range_)
        if (r.first == r.second ? x == r.first
                                : r.first < x && x < r.second) {
          matches = true;
          break;
        }
      if (!matches) {
        *msg = "value out of expected range: " + value;
        return false;
      }
    }
    if (!enumeration_.empty() && !validate_enumeration(value, msg))
      return false;
    if (re_ && !std::regex_match(cif::as_string(value), *re_)) {
      *msg = value + " does not match the " + type_code_ + " regex";
      return false;
    }
    return true;
  }

  bool validate_enumeration(const std::string& val, std::string *msg) const {
    std::string v = cif::as_string(val);
    if (gemmi::in_vector(v, enumeration_))
      return true;
    if (icase_) {
      v = gemmi::to_lower(v);
      if (gemmi::in_vector_f([&v](const std::string& x) { return gemmi::iequal(x, v); },
                             enumeration_))
      return true;
    }
    if (msg) {
      *msg = val + " is not one of the allowed values:";
      for (const std::string& e : enumeration_)
        *msg += "\n\t" + e;
    }
    return false;
  }

private:
  Type type_ = Type::Unset;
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

namespace {
enum class Log { None, Plain, Located };
}

// Collects issues in an optional vector and sends them to the logger.
struct Ddl::Sink {
  const Logger& logger;
  const std::string& source;
  std::vector<DdlIssue>* issues;
  size_t max_examples;    // Ddl::max_per_item, or SIZE_MAX if it is 0
  int n_errors = 0;
  bool in_frame = false;  // issues in save frames do not fail validation

  static DdlIssue make(DdlIssue::Kind kind, bool is_error, const cif::Block& b,
                       const std::string& tag, int line, std::string msg) {
    DdlIssue issue;
    issue.kind = kind;
    issue.is_error = is_error;
    issue.block = b.name;
    issue.tag = tag;
    issue.line = line;
    issue.message = std::move(msg);
    return issue;
  }

  // Log::Plain logs "[block] msg", Log::Located "source:line [block] msg".
  void log(Log how, const std::string& block, int line, const std::string& msg) const {
    if (how == Log::Located)
      logger.level<3>(source, ':', line, " [", block, "] ", msg);
    else if (how == Log::Plain)
      logger.level<3>('[', block, "] ", msg);
  }

  void add(DdlIssue&& issue, Log how) {
    log(how, issue.block, issue.line, issue.message);
    if (in_frame)
      issue.is_error = false;
    if (issue.is_error)
      ++n_errors;
    if (issues)
      issues->push_back(std::move(issue));
  }

  void add(DdlIssue::Kind kind, bool is_error, const cif::Block& b,
           const std::string& tag, int line, std::string msg, Log how,
           const std::string& profiles={}) {
    DdlIssue issue = make(kind, is_error, b, tag, line, std::move(msg));
    issue.profiles = profiles;
    add(std::move(issue), how);
  }

  // adds an example to a grouped issue (count is incremented by the caller)
  void add_example(DdlIssue& issue, int row, std::string text) const {
    if (issues && issue.examples.size() < max_examples)
      issue.examples.push_back(DdlIssue::Example{row, std::move(text)});
  }
};

namespace {

enum class ProfileBase { None, Archive, Deposition };

ProfileBase profile_base(const std::string& name) {
  if (name == "archive")
    return ProfileBase::Archive;
  if (name == "deposition")
    return ProfileBase::Deposition;
  if (name == "none")
    return ProfileBase::None;
  fail("unknown base of mandatory profile: ", name,
       " (expected archive, deposition or none)");
}

Requirement read_requirement(const std::string& raw, bool allow_value) {
  std::string code = gemmi::to_lower(cif::as_string(raw));
  if (code == "no")
    return Requirement::No;
  if (code == "yes")
    return Requirement::Yes;
  if (code == "value" && allow_value)
    return Requirement::Value;
  fail("wrong mandatory_code in mandatory profile: ", code);
}

} // anonymous namespace

void Ddl::add_mandatory_profile(MandatoryProfile profile) {
  if (profile.name.empty() || profile.name == "archive" ||
      profile.name == "deposition" || profile.name == "none")
    fail("mandatory profile can't be named '", profile.name, "'");
  for (const MandatoryProfile& p : profiles_)
    if (p.name == profile.name)
      fail("mandatory profile ", profile.name, " is already defined");
  profile_base(profile.base);  // check the name
  std::map<std::string, Requirement> items;
  for (const auto& it : profile.items) {
    std::string tag = to_lower(it.first);
    if (!find_rules(tag))
      fail("mandatory profile ", profile.name, ": ", it.first, " is not in the dictionary");
    items.emplace(tag, it.second);
  }
  profile.items = std::move(items);
  for (std::string& cat : profile.categories) {
    if (!cat.empty() && cat[0] == '_')
      cat.erase(0, 1);
    cat = to_lower(cat);
    if (!find_rules(cat))
      fail("mandatory profile ", profile.name, ": category ", cat,
           " is not in the dictionary");
  }
  profiles_.push_back(std::move(profile));
}

std::vector<std::string> Ddl::read_mandatory_profiles(const cif::Document& doc) {
  std::vector<std::string> names;
  for (const cif::Block& cb : doc.blocks) {
    cif::Block& block = const_cast<cif::Block&>(cb);
    MandatoryProfile profile;
    profile.name = block.name;
    if (const std::string* base = block.find_value("_gemmi_profile.base"))
      profile.base = cif::as_string(*base);
    for (auto row : block.find("_gemmi_profile_item.", {"name", "mandatory_code"}))
      profile.items[row.str(0)] = read_requirement(row[1], true);
    for (auto row : block.find("_gemmi_profile_category.", {"id", "mandatory_code"}))
      if (read_requirement(row[1], false) == Requirement::Yes)
        profile.categories.push_back(row.str(0));
    add_mandatory_profile(std::move(profile));
    names.push_back(block.name);
  }
  return names;
}

void Ddl::check_mandatory_items(const cif::Block& b, Sink& sink) const {
  // the profiles to check
  struct Profile {
    const std::string* name;
    ProfileBase base;
    const MandatoryProfile* user;
  };
  static const std::string archive_name = "archive", deposition_name = "deposition";
  std::vector<Profile> profiles;
  for (const std::string& name : mandatory_profiles) {
    if (name == archive_name) {
      profiles.push_back({&archive_name, ProfileBase::Archive, nullptr});
    } else if (name == deposition_name) {
      profiles.push_back({&deposition_name, ProfileBase::Deposition, nullptr});
    } else {
      auto it = std::find_if(profiles_.begin(), profiles_.end(),
                             [&](const MandatoryProfile& p) { return p.name == name; });
      if (it == profiles_.end())
        fail("unknown mandatory profile: ", name);
      profiles.push_back({&it->name, profile_base(it->base), &*it});
    }
  }
  if (profiles.empty())
    return;

  // requirement of an item with lower-case tag and _item.mandatory_code mc0;
  // sets *explicit_no if the profile itself says No for this item
  auto requirement = [&](const Profile& p, const std::string& tag, char mc0,
                         bool* explicit_no) {
    *explicit_no = false;
    if (p.user) {
      auto it = p.user->items.find(tag);
      if (it != p.user->items.end()) {
        *explicit_no = (it->second == Requirement::No);
        return it->second;
      }
    }
    if (p.base == ProfileBase::Deposition) {
      auto it = deposition_codes_.find(tag);
      if (it != deposition_codes_.end()) {
        *explicit_no = (it->second == 'n');
        return it->second == 'y' ? Requirement::Yes : Requirement::No;
      }
    }
    if (p.base == ProfileBase::None)
      return Requirement::No;
    return mc0 == 'y' ? Requirement::Yes : Requirement::No;
  };
  // suffix of messages: names of the profiles, omitted if only "archive"
  // is checked (the messages are then the same as before profiles existed)
  const bool only_archive = profiles.size() == 1 &&
                            profiles[0].base == ProfileBase::Archive && !profiles[0].user;
  auto suffix = [&](const std::string& names) {
    return only_archive ? std::string() : " (" + names + ")";
  };
  auto add_name = [](std::string& names, const std::string& name) {
    if (!names.empty())
      names += ", ";
    names += name;
  };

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
  for (const auto& cat_items : categories) {
    size_t n = cat_items.first.size();
    std::string cat_name = cat_items.first.substr(1, n-2);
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
    for (auto i = name_index_.lower_bound(cat_items.first);
         i != name_index_.end() && gemmi::starts_with(i->first, cat_items.first);
         ++i) {
      for (auto row : i->second->find("_item.", {"name", "mandatory_code"})) {
        // mandatory_code can be one of: yes, not, implicit, implicit-ordinal
        char mc0 = row.str(1)[0];
        if (mc0 == 'i')
          implicit_items.push_back(gemmi::to_lower(row.str(0)));
        if (!iequal(row.str(0), i->first))
          continue;
        const std::string& tag = i->first;
        bool present = gemmi::in_vector(tag.substr(n), cat_items.second);
        std::string need_item, need_value;
        for (const Profile& p : profiles) {
          bool explicit_no;
          Requirement req = requirement(p, tag, mc0, &explicit_no);
          if (req != Requirement::No)
            add_name(need_item, *p.name);
          if (req == Requirement::Value)
            add_name(need_value, *p.name);
        }
        if (!present && !need_item.empty()) {
          sink.add(DdlIssue::Kind::MissingItem, true, b, tag, -1,
                   cat("missing mandatory tag: ", tag, suffix(need_item)),
                   Log::Plain, need_item);
        } else if (present && !need_value.empty()) {
          cif::Column col = const_cast<cif::Block&>(b).find_values(tag);
          size_t n_null = std::count_if(col.begin(), col.end(),
                                        [](const std::string& v) { return cif::is_null(v); });
          if (n_null != 0)
            sink.add(DdlIssue::Kind::MissingValue, true, b, tag, col.item()->line_number,
                     cat("mandatory tag without value: ", tag, " (", n_null, " of ",
                         col.length(), " values are ? or .)", suffix(need_value)),
                     Log::Located, need_value);
        }
      }
    }
    // check key items
    for (const std::string& v : cat_block->find_values("_category_key.name")) {
      std::string key = gemmi::to_lower(cif::as_string(v));
      if (!gemmi::starts_with(key, cat_items.first))
        logger.level<3>("inconsistent dictionary: wrong _category_key for ", cat_name);
      if (gemmi::in_vector(key.substr(n), cat_items.second) ||
          // check if the key item is implicit (a feature is used in mmcif_ddl.dic)
          in_vector(key, implicit_items))
        continue;
      // a key is required unless the profile says no for it
      std::string need_key;
      for (const Profile& p : profiles) {
        bool explicit_no;
        requirement(p, key, 'y', &explicit_no);
        if (!explicit_no)
          add_name(need_key, *p.name);
      }
      if (!need_key.empty())
        sink.add(DdlIssue::Kind::MissingKey, true, b, key, -1,
                 cat("missing category key: ", key, suffix(need_key)),
                 Log::Plain, need_key);
    }
  }

  // categories required by user profiles, only in data blocks
  if (sink.in_frame)
    return;
  std::map<std::string, std::string> missing_categories;
  for (const Profile& p : profiles)
    if (p.user)
      for (const std::string& cat_name : p.user->categories)
        if (categories.find(gemmi::cat("_", cat_name, '.')) == categories.end())
          add_name(missing_categories[cat_name], *p.name);
  for (const auto& mc : missing_categories)
    sink.add(DdlIssue::Kind::MissingCategory, true, b, "", -1,
             cat("missing mandatory category: ", mc.first, suffix(mc.second)),
             Log::Plain, mc.second);
}

void Ddl::check_unique_keys_in_loop(const cif::Loop& loop, const Block& block,
                                    Sink& sink) const {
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
    auto key_str = [&](size_t row_pos) {
      return gemmi::join_str(key_positions, " + ", [&](int k) {
        return gemmi::cat(loop.tags[k].substr(dot_pos+1), '=', loop.values[row_pos + k]);
      });
    };
    DdlIssue issue = Sink::make(DdlIssue::Kind::DuplicatedKey, false, block,
                                loop.tags[key_positions[0]], -1, "");
    std::unordered_set<std::string> seen_keys;
    size_t dup_row = 0;
    int dup_counter = 0;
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
        sink.add_example(issue, int(row_pos / loop.width()), key_str(row_pos));
      }
    }
    if (dup_counter != 0) {
      issue.count = dup_counter;
      issue.message = cat("category ", cat_name, " has ", dup_counter, " duplicated key",
                          dup_counter == 1 ? ":\n  " : "s, first one:\n  ", key_str(dup_row));
      sink.add(std::move(issue), Log::Plain);
    }
  }
}

void Ddl::check_parent_link(const ParentLink& link, const cif::Block& b, Sink& sink) const {
  cif::Table child_tab = const_cast<cif::Block&>(b).find(link.child_tags);
  if (!child_tab.ok())
    return;
  cif::Table parent_tab = const_cast<cif::Block&>(b).find(link.parent_tags);
  if (!parent_tab.ok()) {
    sink.add(DdlIssue::Kind::MissingParent, false, b, link.child_tags[0], -1,
             cat("missing ", tags_as_str(link.parent_tags),
                 "\n  parent of ", tags_as_str(link.child_tags)),
             Log::Plain);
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
  DdlIssue issue = Sink::make(DdlIssue::Kind::MissingParent, false, b,
                              link.child_tags[0], -1, "");
  int miss_counter = 0;
  int row_idx = -1;
  std::string first_miss;
  for (const cif::Table::Row row : child_tab) {
    ++row_idx;
    if (std::all_of(row.begin(), row.end(), cif::is_null))
      continue;
    if (parent_hashes.count(row_as_string(row)) == 0) {
      std::string miss = gemmi::join_str(row, '+');
      if (miss_counter == 0)
        first_miss = miss;
      ++miss_counter;
      sink.add_example(issue, row_idx, std::move(miss));
    }
  }
  if (miss_counter != 0) {
    issue.count = miss_counter;
    issue.message = cat(miss_counter, " missing parent(s) in item-linked-group ", link.group,
                        ":\n  child:  ", tags_as_str(link.child_tags),
                        "\n  parent: ", tags_as_str(link.parent_tags),
                        "\n  1st miss: ", first_miss);
    sink.add(std::move(issue), Log::Plain);
  }
}

void Ddl::check_parents(const cif::Block& b, Sink& sink) const {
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
        sink.add(DdlIssue::Kind::MissingParent, false, b, child_tag, -1,
                 cat("parent tag of ", child_tag, " is absent: ", parent_tag),
                 Log::Plain);
      } else {
        std::unordered_set<std::string> parent_hashes;
        for (const std::string& parent : const_cast<cif::Block&>(b).find_values(parent_tag))
          if (!cif::is_null(parent))
            parent_hashes.insert(cif::as_string(parent));
        DdlIssue issue = Sink::make(DdlIssue::Kind::MissingParent, false, b,
                                    child_tag, -1, "");
        cif::Column col = const_cast<cif::Block&>(b).find_values(child_tag);
        int missing_counter = 0;
        for (int i = 0; i < col.length(); ++i) {
          const std::string& child = col[i];
          if (!cif::is_null(child) && parent_hashes.count(cif::as_string(child)) == 0) {
            if (missing_counter++ == 0)
              first_missing = cif::as_string(child);
            sink.add_example(issue, col.item()->type == cif::ItemType::Loop ? i : -1,
                             cif::as_string(child));
          }
        }
        if (missing_counter != 0) {
          issue.count = missing_counter;
          issue.message = cat(missing_counter, " missing parent(s) of ", child_tag,
                              " in ", parent_tag, ", first one: ", first_missing);
          sink.add(std::move(issue), Log::Plain);
        }
      }
    }
  }
  for (const ParentLink& link : parents_)
    if (present.find(link.child_tags[0]) != present.end())
      check_parent_link(link, b, sink);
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
      // _pdbx_item.mandatory_code; without _pdbx_item.name, it is for
      // the item defined in this frame (the first _item.name)
      cif::Block& frame = item.frame;
      if (cif::Column codes = frame.find_values("_pdbx_item.mandatory_code")) {
        cif::Column names = frame.find_values("_pdbx_item.name");
        if (!names)
          names = frame.find_values("_item.name");
        for (int i = 0; i < (int) codes.length(); ++i)
          if (names && i < names.length() && !cif::is_null(codes[i]))
            deposition_codes_.emplace(to_lower(cif::as_string(names[i])),
                                      to_lower(cif::as_string(codes[i]))[0]);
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

bool Ddl::validate_cif(const cif::Document& doc, std::vector<DdlIssue>* issues) const {
  bool ok = true;
  for (const cif::Block& b : doc.blocks)
    if (!validate_block(b, doc.source, issues))
      ok = false;
  return ok;
}

bool Ddl::validate_block(const cif::Block& b, const std::string& source,
                         std::vector<DdlIssue>* issues) const {
  size_t max_examples = max_per_item > 0 ? (size_t) max_per_item : SIZE_MAX;
  Sink sink{logger, source, issues, max_examples};
  return check_block(b, sink);
}

bool Ddl::check_block(const cif::Block& b, Sink& sink) const {
  using Kind = DdlIssue::Kind;
  const int n_errors_before = sink.n_errors;
  std::string msg;
  auto err = [&](Kind kind, const cif::Item& item, const std::string& tag,
                 const std::string& s, Log log=Log::Located) {
    sink.add(kind, true, b, tag, item.line_number, s, log);
  };
  auto unknown = [&](const std::string& tag) {
    if (print_unknown_tags)
      sink.add(Kind::UnknownTag, false, b, tag, -1, "unknown tag " + tag, Log::Plain);
  };
  // validates one column of a loop; only the first invalid value is reported
  auto check_column = [&](const cif::Item& item, size_t col, const std::string& tag,
                          auto& rules) {
    const cif::Loop& loop = item.loop;
    const size_t ncol = loop.tags.size();
    for (size_t j = col; j < loop.values.size(); j += ncol)
      if (!rules.validate_value(loop.values[j], &msg)) {
        DdlIssue issue = Sink::make(Kind::BadValue, true, b, tag, item.line_number,
                                    cat(tag, ": ", msg));
        sink.add_example(issue, int(j / ncol), cif::as_string(loop.values[j]));
        sink.add(std::move(issue), Log::Located);
        break; // stop after first error to avoid clutter
      }
  };
  for (const cif::Item& item : b.items) {
    if (item.type == cif::ItemType::Pair) {
      const std::string& tag = item.pair[0];
      cif::Block* dict_block = find_rules(tag);
      if (!dict_block) {
        unknown(tag);
        continue;
      }
      // validate pair
      if (major_version == 1) {
        Ddl1Rules rules(*dict_block);
        if (rules.is_list() == Trinary::Yes)
          err(Kind::WrongLoop, item, tag, tag + " must be a list");
        if (!rules.validate_value(item.pair[1], &msg))
          err(Kind::BadValue, item, tag, msg);
      } else {
        if (use_context)
          if (const char* bad_ctx = wrong_ddl2_context(*dict_block))
            err(Kind::WrongContext, item, tag, tag + bad_ctx);
        Ddl2Rules rules(*dict_block, this, tag);
        if (!rules.validate_value(item.pair[1], &msg))
          err(Kind::BadValue, item, tag, msg);
      }
    } else if (item.type == cif::ItemType::Loop) {
      const size_t ncol = item.loop.tags.size();
      for (size_t i = 0; i != ncol; i++) {
        const std::string& tag = item.loop.tags[i];
        cif::Block* dict_block = find_rules(tag);
        if (!dict_block) {
          unknown(tag);
          continue;
        }
        // validate column in loop
        if (major_version == 1) {
          Ddl1Rules rules(*dict_block);
          if (rules.is_list() == Trinary::No)
            err(Kind::WrongLoop, item, tag, tag + " in list");
          check_column(item, i, tag, rules);
        } else {
          if (use_context)
            if (const char* bad_ctx = wrong_ddl2_context(*dict_block))
              err(Kind::WrongContext, item, tag, tag + bad_ctx);
          Ddl2Rules rules(*dict_block, this, tag);
          check_column(item, i, tag, rules);
        }
      }
    } else if (item.type == cif::ItemType::Frame) {
      // issues in save frames are reported, but do not fail validation
      bool in_frame = sink.in_frame;
      sink.in_frame = true;
      check_block(item.frame, sink);
      sink.in_frame = in_frame;
    }
  }

  if (major_version == 2) {
    if (use_mandatory)
      check_mandatory_items(b, sink);
    if (use_unique_keys) {
      for (const cif::Item& item : b.items)
        if (item.type == cif::ItemType::Loop)
          check_unique_keys_in_loop(item.loop, b, sink);
    }
    if (use_parents)
      check_parents(b, sink);
  }

  return sink.n_errors == n_errors_before;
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
