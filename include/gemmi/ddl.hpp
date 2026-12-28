// Copyright Global Phasing Ltd.

/// @file
/// @brief DDL1/DDL2 dictionary-based validation of CIF and mmCIF files.

#ifndef GEMMI_DDL_HPP_
#define GEMMI_DDL_HPP_

#include <map>
#include <memory>  // for unique_ptr
#include <regex>
#include "cifdoc.hpp"  // for cif::Document
#include "logger.hpp"  // for Logger

namespace gemmi { namespace cif {

/// A problem found by Ddl::validate_cif() or Ddl::validate_block().
/// Repeated problems of one kind are grouped: one DdlIssue per item for
/// invalid values, per loop for duplicated keys, and per item or linked
/// group for missing parents, with the number of occurrences in `count`.
struct DdlIssue {
  enum class Kind : unsigned char {
    UnknownTag,     ///< tag not defined in the dictionary (print_unknown_tags)
    BadValue,       ///< wrong type, out of range, not allowed or not matching the regex
    WrongLoop,      ///< DDL1: item that must be in a loop is not, or vice versa
    WrongContext,   ///< DDL2: item for PDB internal use or deprecated (use_context)
    MissingItem,    ///< mandatory item is absent (use_mandatory)
    MissingKey,     ///< category key is absent (use_mandatory)
    DuplicatedKey,  ///< repeated category key in a loop (use_unique_keys)
    MissingParent,  ///< parent item or parent value is absent (use_parents)
    MissingValue,   ///< item required with a value has ? or . (use_mandatory)
    MissingCategory,///< required category is absent (use_mandatory)
  };
  /// One occurrence of a grouped problem.
  struct Example {
    int row;           ///< row of the loop (0-based); -1 if not in a loop
    std::string text;  ///< the invalid value, the duplicated key, etc.
  };
  Kind kind = Kind::UnknownTag;
  /// True if the issue makes validation fail; false if it is only reported.
  /// Issues in save frames are only reported (is_error is false).
  bool is_error = false;
  std::string block;    ///< name of the block or save frame
  std::string tag;      ///< tag of the item (of the first item for a group); may be empty
  int line = -1;        ///< line number of the item in the file; -1 if not applicable
  /// Description of the (first) occurrence, without the location.
  std::string message;
  int count = 1;        ///< number of occurrences
  /// The first occurrences (at most Ddl::max_per_item, unless it is 0);
  /// empty for issues that occur only once per item or category.
  std::vector<Example> examples;
  /// For MissingItem, MissingKey, MissingValue and MissingCategory:
  /// the mandatory profiles that require it, separated by commas.
  std::string profiles;
};

/// How an item or category is required in a MandatoryProfile.
enum class Requirement : unsigned char {
  No,     ///< not required
  Yes,    ///< must be present; the value can be ? or .
  Value,  ///< must be present, and no value can be ? or .
};

/// User-defined rules saying which items and categories are mandatory.
///
/// Ddl has two built-in profiles: "archive" (_item.mandatory_code from the
/// dictionary; the default) and "deposition" (_pdbx_item.mandatory_code
/// where the dictionary has it, otherwise as "archive").
/// A user profile starts from one of them, or from "none" (nothing is
/// mandatory), and changes the requirements of the items listed in it.
/// As in DDL2, an item is required only if its category is present;
/// categories listed in a profile must be present in every data block.
/// A category key is required unless the profile says No for it.
struct MandatoryProfile {
  std::string name;
  /// "archive", "deposition" or "none" (only category keys are required)
  std::string base = "archive";
  /// Requirements that replace those of the base, by item tag.
  std::map<std::string, Requirement> items;
  /// Categories (without the leading underscore) that must be present.
  std::vector<std::string> categories;
};

/// Represents a CIF dictionary (DDL1 or DDL2 ontology) for validation.
///
/// A DDL (Data Definition Language) dictionary defines the structure, constraints,
/// and validation rules for CIF data. This class can load and use either:
/// - **DDL1** dictionaries (IUCr core, chemical structures)
/// - **DDL2** dictionaries (macromolecular CIF / mmCIF, used by PDB)
///
/// After loading a dictionary with read_ddl(), you can validate CIF documents
/// against it to check for missing mandatory items, type violations, enumeration
/// violations, unique key violations, and other data integrity issues.
struct GEMMI_DLL Ddl {
  /// Logger for validation messages and warnings.
  /// Member functions use this logger's callback and threshold settings for output.
  Logger logger;

  // Configuration flags - set these before calling read_ddl()

  /// Report unknown tags (tags not defined in the dictionary).
  /// Useful for catching typos in tag names.
  bool print_unknown_tags = true;

  // The following flags apply to DDL2 dictionaries only

  /// Enable validation using regular expression patterns (DDL2 _item_type.code).
  bool use_regex = true;

  /// Use context-dependent validation rules (DDL2).
  /// If true, validates items in specific category contexts.
  bool use_context = false;

  /// Use parent-child item relationships (DDL2 _item_linked and
  /// _pdbx_item_linked_group). If true, reports missing parent items and
  /// values (MissingParent); these are not counted as errors.
  bool use_parents = false;

  /// Validate mandatory items and category keys, as required by the
  /// profiles in mandatory_profiles (by default _item.mandatory_code).
  /// If true, reports MissingItem, MissingKey, MissingValue and
  /// MissingCategory; if false, none of them is checked.
  bool use_mandatory = true;

  /// Validate unique keys in loops (DDL2 _item_linked.key_id).
  /// If true, checks that unique key values don't repeat.
  bool use_unique_keys = true;

  /// How many occurrences of a repeated problem (e.g. invalid values of one
  /// item) are logged and stored in DdlIssue::examples; 0 means all.
  /// The rest is logged as a count, in one more message.
  int max_per_item = 10;

  /// Names of the mandatory profiles checked when use_mandatory is set:
  /// "archive" (_item.mandatory_code from the dictionary), "deposition"
  /// (_pdbx_item.mandatory_code where the dictionary has it, otherwise
  /// _item.mandatory_code) or the name of a profile added with
  /// add_mandatory_profile() or read_mandatory_profiles(). An item is
  /// reported if any of these profiles requires it. A category key is
  /// required unless the profile says no for it. A name listed twice is
  /// checked once; an empty list checks nothing.
  std::vector<std::string> mandatory_profiles = {"archive"};

  /// Check values against the PDBx alternates of three DDL2 attributes:
  /// _pdbx_item_type.code, _pdbx_item_range and _pdbx_item_enumeration
  /// replace _item_type.code, _item_range and _item_enumeration.
  /// Each one is replaced only for items that have the _pdbx_ variant.
  /// Mandatory items are chosen separately, with mandatory_profiles.
  bool use_deposition_checks = false;

  // Read-only fields set when reading a dictionary

  /// Major version of the loaded DDL (1 or 2).
  /// Read from _dictionary_version or similar field in the dictionary.
  int major_version = 0;

  /// Name of the dictionary (e.g., "cif_core.dic" or "mmcif_pdbx_v50").
  /// Read from _dictionary_name (DDL1) or _dictionary.title (DDL2).
  std::string dict_name;

  /// Version string of the dictionary (e.g., "2.0.11").
  /// Read from _dictionary_version or _dictionary.version.
  std::string dict_version;

  Ddl() = default;

  // Copy/assignment deleted: MSVC dllexport cannot handle the unique_ptr
  // member in ddl_docs_. Instances should be moved or held in stable storage.
  Ddl(Ddl const&) = delete;
  Ddl& operator=(Ddl const&) = delete;

  /// Load a DDL dictionary into this validator.
  ///
  /// Parses a DDL1 or DDL2 dictionary document and indexes it for validation.
  /// The document is moved into internal storage to manage its lifetime.
  /// The dictionary version (DDL1 or DDL2) is auto-detected.
  ///
  /// Configuration flags (e.g., use_mandatory, use_regex) should be set
  /// before calling this function.
  ///
  /// @param doc CIF document containing a DDL dictionary (will be moved)
  void read_ddl(cif::Document&& doc);

  /// Add a user-defined mandatory profile; to use it, add its name to
  /// mandatory_profiles. Read the dictionaries first: every item and category
  /// in the profile must be defined in them. Throws std::runtime_error if the
  /// profile is invalid or its name is already used.
  void add_mandatory_profile(MandatoryProfile profile);

  /// Read mandatory profiles from a CIF document, one profile per block,
  /// named after the block:
  ///
  ///     data_programX
  ///     _gemmi_profile.base  archive
  ///     loop_
  ///     _gemmi_profile_item.name
  ///     _gemmi_profile_item.mandatory_code
  ///     '_cell.length_a'  value
  ///     '_exptl.method'   no
  ///     loop_
  ///     _gemmi_profile_category.id
  ///     _gemmi_profile_category.mandatory_code
  ///     atom_site  yes
  ///
  /// Item names must be quoted, as values that start with _ are read as tags.
  /// _gemmi_profile.base is archive (default), deposition or none.
  /// Item codes are no, yes or value; category codes are no or yes.
  /// Calls add_mandatory_profile() for each block. Throws std::runtime_error
  /// on an invalid profile.
  /// @return names of the profiles that were read
  std::vector<std::string> read_mandatory_profiles(const cif::Document& doc);

  /// Validate all blocks in a CIF document against this dictionary.
  ///
  /// Checks all blocks in the document and reports validation errors
  /// via the configured logger.
  ///
  /// @param doc    The CIF document to validate
  /// @param issues If not null, every issue found is appended to it
  /// @return true if validation passes, false if errors are found
  ///
  /// @see validate_block() to validate individual blocks
  bool validate_cif(const cif::Document& doc,
                    std::vector<DdlIssue>* issues=nullptr) const;

  /// Validate a single CIF block against this dictionary.
  ///
  /// Performs all enabled validation checks on the block:
  /// - Mandatory items (if use_mandatory=true)
  /// - Item types and enumeration values
  /// - Regular expression patterns (if use_regex=true)
  /// - Unique keys (if use_unique_keys=true)
  /// - Parent-child relationships (if use_parents=true)
  /// - Unknown tags (if print_unknown_tags=true)
  ///
  /// A missing mandatory item, category key or category, or a missing value
  /// of an item required with a value (with use_mandatory), counts as an
  /// error. Unknown tags, duplicated keys and missing parents are
  /// reported, but do not change the result. Throws std::runtime_error if
  /// mandatory_profiles has an unknown name (checked with use_mandatory,
  /// for DDL2 dictionaries).
  ///
  /// All values are checked. Invalid values of one item are logged up to
  /// max_per_item times, followed by the count of the rest; issues gets one
  /// DdlIssue per item, with the count and up to max_per_item examples.
  /// For an enumeration, the allowed values are listed only with the first
  /// invalid value of an item. Duplicated keys and missing parents are logged
  /// as a count with the first occurrence.
  ///
  /// @param b      The CIF block to validate
  /// @param source Source identifier for error messages (e.g., block name or filename)
  /// @param issues If not null, every issue found is appended to it
  /// @return true if validation passes, false if errors are found
  bool validate_block(const cif::Block& b, const std::string& source,
                      std::vector<DdlIssue>* issues=nullptr) const;

  /// Check audit conformance fields in a CIF document.
  ///
  /// Verifies that the document's audit records match dictionary expectations
  /// (e.g., _audit_conform_dict_name, _audit_conform_dict_version).
  /// Reports mismatches via the logger.
  ///
  /// @param doc The CIF document to check
  void check_audit_conform(const cif::Document& doc) const;

  /// Access the regex patterns loaded from the dictionary.
  ///
  /// Returns a map of tag names to compiled regular expressions
  /// that constrain the format of values for those tags (DDL2 validation).
  ///
  /// @return Map of regex patterns indexed by tag name
  const std::map<std::string, std::regex>& regexes() const { return regexes_; }

private:
  /// Internal representation of DDL2 parent-child item relationships.
  ///
  /// Links parent and child tags that must be coordinated in the data.
  /// Used for enforcing referential integrity (use_parents=true).
  struct ParentLink {
    std::string group;                   ///< Name of the linked group
    std::vector<std::string> child_tags; ///< Child item tags
    std::vector<std::string> parent_tags;///< Parent item tags
  };

  std::vector<std::unique_ptr<cif::Document>> ddl_docs_;
  std::map<std::string, cif::Block*> name_index_;
  std::map<std::string, std::regex> regexes_;
  std::vector<ParentLink> parents_;
  // user-defined mandatory profiles
  std::vector<MandatoryProfile> profiles_;
  // DDL2 _pdbx_item.mandatory_code (first character) by lower-case item tag
  std::map<std::string, char> deposition_codes_;
  // storage for DDL2 _item_linked.child_name -> _item_linked.parent_name
  std::map<std::string, std::string> item_parents_;

  cif::Block* find_rules(const std::string& name) const {
    auto iter = name_index_.find(to_lower(name));
    return iter != name_index_.end() ? iter->second : nullptr;
  }
  struct Sink;  // collects and logs issues, defined in ddl.cpp
  bool check_block(const cif::Block& b, Sink& sink) const;
  void check_mandatory_items(const cif::Block& b, Sink& sink) const;
  void check_unique_keys_in_loop(const cif::Loop& loop, const cif::Block& block,
                                 Sink& sink) const;
  void check_parents(const cif::Block& b, Sink& sink) const;
  void check_parent_link(const ParentLink& link, const cif::Block& b, Sink& sink) const;
  void read_ddl1_block(cif::Block& block);
  void read_ddl2_block(cif::Block& block);

  template<class... Args> void warn(const cif::Block& b, Args const&... args) const {
    logger.level<3>('[', b.name, "] ", args...);
  }
};

}} // namespace gemmi::cif
#endif
