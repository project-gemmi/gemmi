// Copyright Global Phasing Ltd.

#include "gemmi/ddl.hpp"
#include "gemmi/numb.hpp"  // for as_number
#include <cstdint>   // for uint32_t, uint64_t
#include <cmath>      // for INFINITY
#include <algorithm>  // for find
#include <functional> // for hash
#include <utility>    // for pair
#include <cstdint>    // for SIZE_MAX
#include <unordered_set>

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

// values are short, a loop is faster than a call to memcmp
bool same_bytes(const char* a, size_t len, const char* b, size_t len2) {
  if (len != len2)
    return false;
  for (size_t i = 0; i != len; ++i)
    if (a[i] != b[i])
      return false;
  return true;
}

bool same_raw(const std::string& a, const std::string& b) {
  return same_bytes(a.data(), a.size(), b.data(), b.size());
}

// Borrow the bytes of as_string(v), or return nullptr for a lone quote.
const char* value_bytes(const std::string& v, size_t* len) {
  *len = 0;
  if (v.empty() || cif::is_null(v))
    return v.data();
  size_t trim = 0;
  if (v[0] == '"' || v[0] == '\'')
    trim = 2;
  else if (v[0] == ';' && v.size() > 2 && v[v.size() - 2] == '\n')
    trim = v[v.size() - 3] == '\r' ? 4 : 3;
  if (trim > v.size())
    return nullptr;
  *len = v.size() - trim;
  return v.data() + (trim != 0 ? 1 : 0);
}

// The set borrows column strings, which must remain unchanged while in use.
class BorrowedValueSet {
public:
  bool insert(const std::string& v, const char* p, size_t len) {
    if (slots_.empty())
      slots_.resize(16, Slot{nullptr, 0});
    size_t h = hash(p, len);
    Slot& slot = find_slot(p, len, h);
    if (slot.value != nullptr)
      return true;
    if (size_ == slots_.size() / 2 && slots_.size() > slots_.max_size() / 2)
      return false;
    slot = Slot{&v, h};
    if (++size_ > slots_.size() / 2)
      grow();
    return true;
  }
  bool contains(const char* p, size_t len) {
    return !slots_.empty() && find_slot(p, len, hash(p, len)).value != nullptr;
  }
  size_t slot_bytes() const { return slots_.capacity() * sizeof(Slot); }
private:
  struct Slot {
    const std::string* value;
    size_t hash;
  };
  std::vector<Slot> slots_;
  size_t size_ = 0;

  static size_t hash(const char* p, size_t len) {
    size_t h = 2166136261U;  // FNV-1a
    for (size_t i = 0; i != len; ++i)
      h = (h ^ (unsigned char) p[i]) * 16777619U;
    return h ^ (h >> 15);  // FNV-1a mixes only upwards, the low bits are used here
  }
  Slot& find_slot(const char* p, size_t len, size_t h) {
    size_t mask = slots_.size() - 1;
    for (size_t i = h & mask; ; i = (i + 1) & mask) {
      Slot& slot = slots_[i];
      if (slot.value == nullptr)
        return slot;
      if (slot.hash == h) {
        size_t len2;
        const char* candidate = value_bytes(*slot.value, &len2);
        if (same_bytes(p, len, candidate, len2))
          return slot;
      }
    }
  }
  void grow() {
    std::vector<Slot> old(2 * slots_.size(), Slot{nullptr, 0});
    old.swap(slots_);
    size_t mask = slots_.size() - 1;
    for (const Slot& slot : old)
      if (slot.value != nullptr) {
        size_t i = slot.hash & mask;
        while (slots_[i].value != nullptr)
          i = (i + 1) & mask;
        slots_[i] = slot;
      }
  }
};

bool add_parent_values(cif::Column parents, BorrowedValueSet& parent_set) {
  const std::string* prev = nullptr;
  size_t len;
  for (const std::string& parent : parents) {
    if (!cif::is_null(parent) && !(prev && same_raw(*prev, parent))) {
      const char* p = value_bytes(parent, &len);
      if (p == nullptr || !parent_set.insert(parent, p, len))
        return false;
    }
    prev = &parent;
  }
  return true;
}

// Leave the outputs untouched if the caller needs to use the original path.
bool count_missing_values(BorrowedValueSet& parent_set, cif::Column children,
                          int& missing_counter, std::string& first_missing) {
  const std::string* prev = nullptr;
  size_t len;
  int counter = 0;
  const std::string* first = nullptr;
  bool missing = false;
  for (const std::string& child : children) {
    if (!(prev && same_raw(*prev, child))) {
      missing = false;
      if (!cif::is_null(child)) {
        const char* p = value_bytes(child, &len);
        if (p == nullptr)
          return false;
        missing = !parent_set.contains(p, len);
      }
    }
    prev = &child;
    if (missing && counter++ == 0)
      first = &child;
  }
  missing_counter = counter;
  if (first)
    first_missing = cif::as_string(*first);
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
  bool validate_value(const std::string& value, std::string* msg) const {
    if (cif::is_null(value))
      return true;
    double x = 0;
    if (!range_.empty() || (is_float_ && !simple_decimal(value)))
      x = cif::as_number(value);
    if (is_float_ && std::isnan(x)) {
      if (msg)
        *msg = "expected number, got: " + value;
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
        if (msg)
          *msg = "value out of expected range: " + value;
        return false;
      }
    }
    if (!enumeration_.empty() && !validate_enumeration(value, msg))
      return false;
    if (re_ && !std::regex_match(cif::as_string(value), *re_)) {
      if (msg)
        *msg = value + " does not match the " + type_code_ + " regex";
      return false;
    }
    return true;
  }

  bool validate_enumeration(const std::string& val, std::string* msg) const {
    if (value_in_enumeration(val, enumeration_, icase_))
      return true;
    if (msg) {
      *msg = val + " is not one of the allowed values:";
      for (const std::string& e : enumeration_)
        *msg += "\n\t" + e;
    }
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
    if (!items.emplace(tag, it.second).second)
      fail("mandatory profile ", profile.name, ": ", it.first, " is given twice");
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
      if (!profile.items.emplace(row.str(0), read_requirement(row[1], true)).second)
        fail("mandatory profile ", block.name, ": ", row.str(0), " is given twice");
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
    // a profile listed twice is checked once
    if (std::any_of(profiles.begin(), profiles.end(),
                    [&](const Profile& p) { return *p.name == name; }))
      continue;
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
    // a missing category key is reported below as MissingKey, not as MissingItem
    std::vector<std::string> keys;
    for (const std::string& v : cat_block->find_values("_category_key.name"))
      keys.push_back(gemmi::to_lower(cif::as_string(v)));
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
          if (in_vector(gemmi::to_lower(tag), keys))
            continue;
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
    for (const std::string& key : keys) {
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
    // a category without _category_key.name has no key positions
    DdlIssue issue = Sink::make(DdlIssue::Kind::DuplicatedKey, false, block,
                                loop.tags[key_positions.empty() ? 0 : key_positions[0]],
                                -1, "");
    size_t dup_row = 0;
    int dup_counter = 0;
    const bool checked = key_positions.size() == 1
        ? check_dense_unique_key(loop, key_positions[0], dup_row, dup_counter)
        : check_integer_tuple_keys(loop, key_positions, dup_row, dup_counter);
    // the fast checks only count; duplicates are found again here, with examples
    if (!checked || dup_counter != 0) {
      dup_row = 0;
      dup_counter = 0;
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
          sink.add_example(issue, int(row_pos / loop.width()), key_str(row_pos));
        }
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

namespace {

// Preserve row_as_string()'s distinction between null and empty text.
const char* row_key_part(const std::string& v, size_t* len) {
  static const char nul = '\0';
  if (cif::is_null(v)) {
    *len = 1;
    return &nul;
  }
  return value_bytes(v, len);
}

// Hash of a row; false if a value has '\v', the separator in row_as_string(),
// or cannot be decoded by row_key_part().
bool row_key_hash(const cif::Table::Row& row, size_t* h) {
  *h = 2166136261U;  // FNV-1a, with a separator that is not '\v'
  for (size_t k = 0; k != row.size(); ++k) {
    size_t len;
    const char* p = row_key_part(row[k], &len);
    if (p == nullptr)
      return false;
    for (size_t i = 0; i != len; ++i) {
      if (p[i] == '\v')
        return false;
      *h = (*h ^ (unsigned char) p[i]) * 16777619U;
    }
    *h = (*h ^ 0x100) * 16777619U;
  }
  *h ^= *h >> 15;  // FNV-1a mixes only upwards, the low bits are used here
  return true;
}

// Equal row_as_string() if no value has '\v' (rows checked by row_key_hash()).
bool same_row_key(const cif::Table::Row& a, const cif::Table::Row& b) {
  for (size_t k = 0; k != a.size(); ++k) {
    size_t len, len2;
    const char* p = row_key_part(a[k], &len);
    const char* p2 = row_key_part(b[k], &len2);
    if (!same_bytes(p, len, p2, len2))
      return false;
  }
  return true;
}

bool same_raw_values(const cif::Table::Row& a, const cif::Table::Row& b) {
  for (size_t k = 0; k != a.size(); ++k)
    if (!same_raw(a[k], b[k]))
      return false;
  return true;
}

constexpr size_t no_row = size_t(-1);

struct RowSlot {
  size_t hash;
  size_t row;
};

RowSlot& find_row_slot(std::vector<RowSlot>& slots, cif::Table& indexed,
                       const cif::Table::Row& row, size_t hash) {
  size_t mask = slots.size() - 1;
  for (size_t i = hash & mask; ; i = (i + 1) & mask) {
    RowSlot& slot = slots[i];
    if (slot.row == no_row ||
        (slot.hash == hash && same_row_key(row, indexed[slot.row])))
      return slot;
  }
}

bool grow_row_slots(std::vector<RowSlot>& slots) {
  if (slots.size() > slots.max_size() / 2)
    return false;
  std::vector<RowSlot> old(2 * slots.size(), RowSlot{0, no_row});
  old.swap(slots);
  size_t mask = slots.size() - 1;
  for (const RowSlot& slot : old)
    if (slot.row != no_row) {
      size_t i = slot.hash & mask;
      while (slots[i].row != no_row)
        i = (i + 1) & mask;
      slots[i] = slot;
    }
  return true;
}

// Index parent rows when they are the smaller or equal side.
bool count_missing_rows_forward(cif::Table& child_tab, cif::Table& parent_tab,
                                int& miss_counter, std::string& first_miss) {
  std::vector<RowSlot> slots(16, RowSlot{0, no_row});
  size_t distinct_count = 0;
  for (size_t i = 0; i != parent_tab.length(); ++i) {
    cif::Table::Row row = parent_tab[i];
    if (i != 0 && same_raw_values(row, parent_tab[i-1]))
      continue;
    size_t h;
    if (!row_key_hash(row, &h))
      return false;
    RowSlot& slot = find_row_slot(slots, parent_tab, row, h);
    if (slot.row != no_row)
      continue;
    slot = RowSlot{h, i};
    if (++distinct_count > slots.size() / 2 && !grow_row_slots(slots))
      return false;
  }
  int counter = 0;
  size_t first = no_row;
  bool missing = false;
  for (size_t i = 0; i != child_tab.length(); ++i) {
    cif::Table::Row row = child_tab[i];
    if (i == 0 || !same_raw_values(row, child_tab[i-1])) {
      missing = false;
      if (!std::all_of(row.begin(), row.end(), cif::is_null)) {
        size_t h;
        if (!row_key_hash(row, &h))
          return false;
        missing = find_row_slot(slots, parent_tab, row, h).row == no_row;
      }
    }
    if (missing && counter++ == 0)
      first = i;
  }
  miss_counter = counter;
  if (first != no_row)
    first_miss = gemmi::join_str(child_tab[first], '+');
  return true;
}

// Index the smaller side. A false result leaves the outputs untouched
// so the caller can retry with joined keys.
bool count_missing_rows(cif::Table& child_tab, cif::Table& parent_tab,
                        int& miss_counter, std::string& first_miss) {
  const size_t nrows = child_tab.length();
  if (nrows >= parent_tab.length())
    return count_missing_rows_forward(child_tab, parent_tab, miss_counter, first_miss);
  std::vector<RowSlot> slots(16, RowSlot{0, no_row});
  // Each child points to the first row with the same key. All-null rows
  // have no representative. Parent matches clear the representative's entry.
  std::vector<size_t> representative(nrows, no_row);
  size_t distinct_count = 0;
  for (size_t i = 0; i != nrows; ++i) {
    cif::Table::Row row = child_tab[i];
    if (std::all_of(row.begin(), row.end(), cif::is_null))
      continue;
    if (i != 0 && representative[i-1] != no_row && same_raw_values(row, child_tab[i-1])) {
      representative[i] = representative[i-1];
      continue;
    }
    size_t h;
    if (!row_key_hash(row, &h))
      return false;
    RowSlot& slot = find_row_slot(slots, child_tab, row, h);
    if (slot.row == no_row) {
      slot = RowSlot{h, i};
      representative[i] = i;
      if (++distinct_count > slots.size() / 2 && !grow_row_slots(slots))
        return false;
    } else {
      representative[i] = slot.row;
    }
  }
  for (size_t i = 0; i != parent_tab.length(); ++i) {
    cif::Table::Row row = parent_tab[i];
    if (i != 0 && same_raw_values(row, parent_tab[i-1]))
      continue;
    size_t h;
    if (!row_key_hash(row, &h))
      return false;
    const RowSlot& slot = find_row_slot(slots, child_tab, row, h);
    if (slot.row != no_row)
      representative[slot.row] = no_row;
  }
  for (size_t i = 0; i != nrows; ++i) {
    size_t first = representative[i];
    if (first != no_row && representative[first] != no_row && miss_counter++ == 0)
      first_miss = gemmi::join_str(child_tab[i], '+');
  }
  return true;
}

} // anonymous namespace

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
  DdlIssue issue = Sink::make(DdlIssue::Kind::MissingParent, false, b,
                              link.child_tags[0], -1, "");
  int miss_counter = 0;
  int row_idx = -1;
  std::string first_miss;
  if (!count_missing_rows(child_tab, parent_tab, miss_counter, first_miss) ||
      miss_counter != 0) {
    // the fast check only counts; misses are found again here, with examples
    miss_counter = 0;
    std::unordered_set<std::string> parent_hashes;
    for (const cif::Table::Row row : parent_tab)
      parent_hashes.insert(row_as_string(row));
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
  // Drop borrowed indexes before warnings: the logger may mutate the block.
  std::vector<std::pair<const std::string*, BorrowedValueSet>> parent_sets;
  size_t parent_sets_bytes = 0;
  auto drop_parent_sets = [&] {
    parent_sets.clear();
    parent_sets_bytes = 0;
  };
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
        drop_parent_sets();
        sink.add(DdlIssue::Kind::MissingParent, false, b, child_tag, -1,
                 cat("parent tag of ", child_tag, " is absent: ", parent_tag),
                 Log::Plain);
      } else {
        int missing_counter = 0;
        bool ok = true;
        {
          BorrowedValueSet new_set;
          BorrowedValueSet* parent_set = nullptr;
          for (auto& cached : parent_sets)
            if (*cached.first == parent_tag) {
              parent_set = &cached.second;
              break;
            }
          if (!parent_set) {
            parent_set = &new_set;
            ok = add_parent_values(const_cast<cif::Block&>(b).find_values(parent_tag), new_set);
          }
          ok = ok && count_missing_values(*parent_set,
                                          const_cast<cif::Block&>(b).find_values(child_tag),
                                          missing_counter, first_missing);
          const size_t max_cached_slot_bytes = size_t(1) << 20;
          if (ok && missing_counter == 0 && parent_set == &new_set && parent_sets.size() < 32 &&
              new_set.slot_bytes() <= max_cached_slot_bytes - parent_sets_bytes) {
            parent_sets_bytes += new_set.slot_bytes();
            parent_sets.emplace_back(&parent_tag, std::move(new_set));
          }
        }
        // the fast check only counts; misses are found again here, with examples
        if (!ok || missing_counter != 0) {
          drop_parent_sets();
          missing_counter = 0;
          first_missing.clear();
          std::unordered_set<std::string> parent_hashes;
          for (const std::string& parent : const_cast<cif::Block&>(b).find_values(parent_tag))
            if (!cif::is_null(parent))
              parent_hashes.insert(cif::as_string(parent));
          DdlIssue issue = Sink::make(DdlIssue::Kind::MissingParent, false, b,
                                      child_tag, -1, "");
          cif::Column col = const_cast<cif::Block&>(b).find_values(child_tag);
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
  }
  drop_parent_sets();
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
      if (item.type == cif::ItemType::Frame &&
          item.frame.has_tag("_item_linked.child_name"))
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
  // validates one column of a loop; invalid values give one grouped issue
  auto check_column = [&](const cif::Item& item, size_t col, const std::string& tag,
                          auto& rules, bool hash_values) {
    const cif::Loop& loop = item.loop;
    const size_t ncol = loop.tags.size();
    DdlIssue issue = Sink::make(Kind::BadValue, true, b, tag, item.line_number, "");
    size_t n_bad = 0;
    // Repeated codes need not be adjacent. Valid values are borrowed only while
    // nothing is logged: the logger may change the loop.
    const std::string* valid[256] = {};
    for (size_t j = col; j < loop.values.size(); j += ncol) {
      const std::string& value = loop.values[j];
      size_t slot = hash_values ? std::hash<std::string>{}(value) % 256 : 0;
      if (valid[slot] && *valid[slot] == value)
        continue;
      // messages are needed only for the issue and for logged values
      bool shown = n_bad < sink.max_examples;
      if (rules.validate_value(value, shown ? &msg : nullptr)) {
        valid[slot] = &value;
        continue;
      }
      ++n_bad;
      if (!shown)
        continue;
      std::fill(std::begin(valid), std::end(valid), nullptr);
      std::string bad_msg = cat(tag, ": ", msg);
      if (n_bad == 1) {
        issue.message = bad_msg;
      } else {
        // the list of allowed values is given only with the first invalid value;
        // the value itself can have newlines (text field), so find the list
        static const std::string list_start = " is not one of the allowed values:";
        size_t pos = bad_msg.rfind(list_start);
        if (pos != std::string::npos) {
          bad_msg.resize(pos + list_start.size() - 1);  // without ':' and the list
          bad_msg += " (see above)";
        }
      }
      sink.add_example(issue, int(j / ncol), cif::as_string(value));
      sink.log(Log::Located, b.name, item.line_number, bad_msg);
    }
    if (n_bad != 0) {
      if (n_bad > sink.max_examples)
        sink.log(Log::Located, b.name, item.line_number,
                 cat(tag, ": ... and ", n_bad - sink.max_examples, " more"));
      issue.count = int(n_bad);
      sink.add(std::move(issue), Log::None);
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
          check_column(item, i, tag, rules, false);
        } else {
          if (use_context)
            if (const char* bad_ctx = wrong_ddl2_context(*dict_block))
              err(Kind::WrongContext, item, tag, tag + bad_ctx);
          Ddl2Rules rules(*dict_block, this, tag);
          if (rules.has_checks())
            check_column(item, i, tag, rules, rules.has_regex());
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
