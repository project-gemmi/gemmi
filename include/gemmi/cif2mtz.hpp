/// @file
/// @brief Convert structure factor data from mmCIF to MTZ format
///
/// Provides CifToMtz for converting reflection data from PDB/mmCIF format
/// to CCP4 MTZ binary format. Handles both merged and unmerged data,
/// including anomalous and old-style anomalous structures.

// Copyright 2021 Global Phasing Ltd.
//
// A class for converting SF-mmCIF to MTZ (merged or unmerged).

#ifndef GEMMI_CIF2MTZ_HPP_
#define GEMMI_CIF2MTZ_HPP_

#include <algorithm>     // for all_of, equal
#include <array>
#include <map>
#include <set>
#include <unordered_map>
#include <utility>
#include "cifdoc.hpp"   // for Loop, as_int, ...
#include "fail.hpp"     // for fail
#include "intensit.hpp" // for DataType
#include "logger.hpp"   // for Logger
#include "mtz.hpp"      // for Mtz
#include "numb.hpp"     // for as_number
#include "refln.hpp"    // for ReflnBlock
#include "version.hpp"  // for GEMMI_VERSION

namespace gemmi {

/// @brief Check if reflection block uses old-style anomalous data format.
///
/// "Old-style" anomalous or unmerged data is expected to have only these tags:
/// index_h/k/l, wavelength_id, crystal_id, scale_group_code, status,
/// and either (intensity_meas/sigma) or (F_meas_au/sigma).
///
/// @param rb ReflnBlock to check
/// @param data_type Expected data type (Unmerged or Anomalous)
/// @return true if all tags in the reflection loop match the old-style subset
inline bool possible_old_style(const ReflnBlock& rb, DataType data_type) {
  if (rb.refln_loop == nullptr)
    return false;
  for (const std::string& tag : rb.refln_loop->tags) {
    if (tag.size() < 7 + 6)
      return false;
    int tag_id = ialpha4_id(tag.c_str() + 7);
    if (tag_id != ialpha4_id("inde") &&  // index_[hkl]
        tag_id != ialpha4_id("wave") &&  // wavelength_id
        tag_id != ialpha4_id("crys") &&  // crystal_id
        tag_id != ialpha4_id("scal") &&  // scale_group_code
        tag_id != ialpha4_id("stat") &&  // status
        tag_id != ialpha4_id("inte") &&  // intensity_meas, intensity_sigma
        (data_type == DataType::Unmerged ||
         (tag_id != ialpha4_id("F_me") &&  // F_meas_au, F_meas_sigma_au
          tag != "_refln.pdbx_r_free_flag")))
      return false;
  }
  return true;
}

/// @brief Check if _refln has repeated observations of the same reflections.
///
/// Used to tell unmerged data from merged data in which HKLs repeat under
/// symmetry for other reasons. Merged data may also have a few duplicated
/// reflections, so repeated observations must make up at least 3% of the rows
/// with intensities. (In old-style blocks from the PDB it is below 1% in merged
/// data and above 10% in unmerged data.)
/// These do not count as repeated observations:
/// - rows without any intensity (both intensity_meas and intensity_sigma null),
/// - exact copies of the row in which the reflection was first listed,
/// - rows that differ in crystal_id, wavelength_id or scale_group_code
///   (several merged datasets in one loop),
/// - a pair of Friedel mates, (h k l) and (-h -k -l), also when the reflection
///   is centric, i.e. when the mates are also related by a rotation.
///
/// @param loop The _refln loop
/// @param sg Space group (null → false is returned)
/// @return true if at least 3% of the observations are repeated ones
inline bool has_repeated_observations(const cif::Loop& loop, const SpaceGroup* sg) {
  if (!sg)
    return false;
  std::array<int, 3> hkl_pos, group_pos;
  std::array<int, 2> value_pos;
  hkl_pos[0] = loop.find_tag_lc("_refln.index_h");
  hkl_pos[1] = loop.find_tag_lc("_refln.index_k");
  hkl_pos[2] = loop.find_tag_lc("_refln.index_l");
  group_pos[0] = loop.find_tag_lc("_refln.crystal_id");
  group_pos[1] = loop.find_tag_lc("_refln.wavelength_id");
  group_pos[2] = loop.find_tag_lc("_refln.scale_group_code");
  value_pos[0] = loop.find_tag_lc("_refln.intensity_meas");
  value_pos[1] = loop.find_tag_lc("_refln.intensity_sigma");
  for (int pos : hkl_pos)
    if (pos == -1)
      return false;

  struct Seen {
    Miller hkl;  // original indices of the first observation
    const std::string* row;
    bool has_mate;  // the other one was (-h -k -l)
  };
  // separate maps for F+ and F-
  using SeenMaps = std::array<std::unordered_map<Miller, Seen, MillerHash>, 2>;
  std::map<std::array<std::string, 3>, SeenMaps> groups;
  ReciprocalAsu asu(sg);
  GroupOps gops = sg->operations();
  bool centric = gops.is_centrosymmetric();
  size_t observed = 0;
  size_t repeated = 0;
  for (size_t i = 0; i < loop.values.size(); i += loop.width()) {
    const std::string* row = &loop.values[i];
    if (std::all_of(value_pos.begin(), value_pos.end(),
                    [&](int pos) { return pos == -1 || cif::is_null(row[pos]); }))
      continue;
    ++observed;
    std::array<std::string, 3> group;
    for (size_t j = 0; j < 3; ++j)
      if (group_pos[j] != -1)
        group[j] = row[group_pos[j]];
    Miller hkl;
    for (size_t j = 0; j < 3; ++j)
      hkl[j] = cif::as_int(row[hkl_pos[j]]);
    auto hkl_sign = asu.to_asu_sign(hkl, gops);
    bool plus = hkl_sign.second || centric;
    auto r = groups[group][plus ? 0 : 1].emplace(hkl_sign.first, Seen{hkl, row, false});
    Seen& first = r.first->second;
    if (r.second || std::equal(row, row + loop.width(), first.row))
      continue;
    if (!first.has_mate && hkl == Miller{{-first.hkl[0], -first.hkl[1], -first.hkl[2]}})
      first.has_mate = true;
    else
      ++repeated;
  }
  return repeated != 0 && repeated >= 0.03 * observed;
}


/// @brief Convert old-style anomalous data to modern PDBx format.
///
/// Before _refln.pdbx_F_plus/minus was introduced, anomalous data was
/// stored as two F_meas_au reflections, e.g. (1,1,3) and (-1,-1,-3).
/// This function transcribes it to the modern PDBx/mmCIF storage:
/// - _refln.F_meas_au → pdbx_F_plus / pdbx_F_minus
/// - _refln.F_meas_sigma_au → pdbx_F_plus_sigma / pdbx_F_minus_sigma
/// - _refln.intensity_meas/sigma → pdbx_I_plus/I_minus and sigmas
///
/// Reflections are moved to the ASU, and when both +/- forms exist for
/// the same HKL, they are merged (missing values set to '.').
///
/// @param loop CIF loop containing old-style anomalous data
/// @param sg Space group for ASU determination (null → P1)
/// @return New loop with reflections in standard pdbx format
inline cif::Loop transcript_old_anomalous_to_standard(const cif::Loop& loop,
                                                      const SpaceGroup* sg) {
  std::vector<int> positions;
  positions.reserve(13);  // usually less, but it doesn't matter
  for (const char* tag : {"_refln.index_h", "_refln.index_k", "_refln.index_l"}) {
    int pos = loop.find_tag_lc(tag);
    if (pos == -1)
      fail("while reading old anomalous: _refln.index_{h,k,l} not found");
    positions.push_back(pos);
  }
  for (const char* tag : {"_refln.status", "_refln.pdbx_r_free_flag"}) {
    int pos = loop.find_tag_lc(tag);
    if (pos != -1)
      positions.push_back(pos);
  }

  cif::Loop ret;
  ret.tags.reserve(positions.size());
  for (int p : positions)
    ret.tags.push_back(loop.tags[p]);
  const char* old_labels[2][2] = {
    {"_refln.F_meas_au", "_refln.F_meas_sigma_au"},
    {"_refln.intensity_meas", "_refln.intensity_sigma"}
  };
  const char* new_labels[2][4] = {
    {"_refln.pdbx_F_plus", "_refln.pdbx_F_plus_sigma",
     "_refln.pdbx_F_minus", "_refln.pdbx_F_minus_sigma"},
    {"_refln.pdbx_I_plus", "_refln.pdbx_I_plus_sigma",
     "_refln.pdbx_I_minus", "_refln.pdbx_I_minus_sigma"}
  };
  size_t common_tags = positions.size();
  for (int n = 0; n < 2; ++n) {
    int idx = loop.find_tag(old_labels[n][0]);
    if (idx >= 0 && idx+1 < (int)loop.width() && loop.tags[idx+1] == old_labels[n][1]) {
      positions.insert(positions.end(), {idx, idx+1, idx, idx+1});
      ret.tags.insert(ret.tags.end(), new_labels[n], new_labels[n] + 4);
    }
  }
  if (common_tags == positions.size())
    fail("while reading old anomalous: _refln has neither F_meas_au nor intensity_meas");

  ret.values.reserve(loop.length() * ret.width());  // upper bound
  std::unordered_map<Miller, std::string*, MillerHash> seen;
  if (!sg)
    sg = &get_spacegroup_p1();
  ReciprocalAsu asu(sg);
  GroupOps gops = sg->operations();
  for (size_t i = 0; i < loop.values.size(); i += loop.width()) {
    const std::string* row = &loop.values[i];
    Miller hkl;
    for (size_t j = 0; j < 3; ++j)
      hkl[j] = cif::as_int(row[positions[j]]);
    auto hkl_sign = asu.to_asu_sign(hkl, gops);
    // pointers don't change, .reserve() above prevents re-allocations
    std::string* new_row = ret.values.data() + ret.values.size();
    auto r = seen.emplace(hkl_sign.first, new_row);
    bool sign = hkl_sign.second;
    if (r.second) {  // adding a new row
      for (int p : positions)
        ret.values.push_back(row[p]);
      // Don't move hkl to asu here, only change the sign if F- is before F+.
      if (!sign)  // negative sign
        for (int j = 0; j < 3; ++j)
          new_row[j] = std::to_string(-hkl[j]);
      size_t first_absent = common_tags + (sign ? 2 : 0);
      for (size_t j = first_absent; j < ret.width(); j += 4) {
        new_row[j] = ".";
        new_row[j+1] = ".";
      }
    } else {  // modifying existing row
      std::string* modified_row = r.first->second;
      if (sign)  // positive sign - this hkl might be better
        for (int j = 0; j < 3; ++j)
          modified_row[j] = row[positions[j]];
      // if a status or free flag value differs, set it to null
      for (size_t j = 3; j < common_tags; ++j)
        if (modified_row[j] != row[positions[j]])
          modified_row[j] = ".";
      for (size_t j = common_tags + (sign ? 0 : 2); j < ret.width(); j += 4) {
        modified_row[j] = row[positions[j]];
        modified_row[j+1] = row[positions[j+1]];
      }
    }
  }

  return ret;
}


/// @brief Converter from CIF reflection data to MTZ format.
///
/// Handles conversion of structure factor data from mmCIF format
/// (PDB/wwPDB standard) to MTZ format (CCP4 binary format).
/// Supports both merged and unmerged reflection data, with configurable
/// column mappings from CIF _refln tags to MTZ column labels and types.
///
/// Uses a specification (default or custom) to map CIF tags to MTZ columns,
/// handling code-to-number translation for categorical data (e.g., FreeR flags).
struct CifToMtz {
  /// @brief Get the default column mapping specification.
  ///
  /// Returns static arrays of mapping lines. Each line has format:
  /// `cif_tag mtz_label col_type dataset_id [code_mapping]`
  /// where code_mapping (optional) is a comma-separated list of `code=value` pairs.
  ///
  /// For merged data: includes FreeR_flag, intensities, structure factors,
  /// anomalous pairs, calculated phases, and weight/FOM columns.
  ///
  /// For unmerged data: includes intensity_meas, detector coordinates, and rotation angle.
  ///
  /// @param for_merged true for merged data, false for unmerged
  /// @return Pointer to null-terminated array of specification strings
  // Alternative mmCIF tags for the same MTZ label should be consecutive
  static const char** default_spec(bool for_merged) {
    static const char* merged[] = {
      "pdbx_r_free_flag FreeR_flag I 0",
      "status FreeR_flag I 0 o=1,f=0",
      "intensity_meas IMEAN J 1",
      "F_squared_meas IMEAN J 1",
      "intensity_sigma SIGIMEAN Q 1",
      "F_squared_sigma SIGIMEAN Q 1",
      "pdbx_I_plus I(+) K 1",
      "pdbx_I_plus_sigma SIGI(+) M 1",
      "pdbx_I_minus I(-) K 1",
      "pdbx_I_minus_sigma SIGI(-) M 1",
      "F_meas FP F 1",
      "F_meas_au FP F 1",
      "F_meas_sigma SIGFP Q 1",
      "F_meas_sigma_au SIGFP Q 1",
      "pdbx_F_plus F(+) G 1",
      "pdbx_F_plus_sigma SIGF(+) L 1",
      "pdbx_F_minus F(-) G 1",
      "pdbx_F_minus_sigma SIGF(-) L 1",
      "pdbx_anom_difference DP D 1",
      "pdbx_anom_difference_sigma SIGDP Q 1",
      "F_calc FC F 1",
      "F_calc_au FC F 1",
      "phase_calc PHIC P 1",
      "pdbx_F_calc_with_solvent F-model F 1",
      "pdbx_phase_calc_with_solvent PHIF-model P 1",
      "fom FOM W 1",
      "weight FOM W 1",
      "pdbx_HL_A_iso HLA A 1",
      "pdbx_HL_B_iso HLB A 1",
      "pdbx_HL_C_iso HLC A 1",
      "pdbx_HL_D_iso HLD A 1",
      "pdbx_FWT FWT F 1",
      "pdbx_PHWT PHWT P 1",
      "pdbx_DELFWT DELFWT F 1",
      "pdbx_DELPHWT PHDELWT P 1",
      nullptr
    };
    static const char* unmerged[] = {
      "intensity_meas I J 0",  // for unmerged data is category refln
      "intensity_net I J 0",
      "intensity_sigma SIGI Q 0",
      "pdbx_detector_x XDET R 0",
      "pdbx_detector_y YDET R 0",
      "pdbx_scan_angle ROT R 0",
      nullptr
    };
    return for_merged ? merged : unmerged;
  }

  /// @brief Specification entry mapping a CIF tag to an MTZ column.
  struct Entry {
    std::string refln_tag;           ///< CIF _refln.* tag name (without prefix)
    std::string col_label;           ///< MTZ column label
    char col_type;                   ///< MTZ column type code (H,K,L,F,Q,J,P,etc.)
    int dataset_id;                  ///< Dataset id for merged data (0 or 1)
    /// Code-to-number mappings for categorical data (e.g., FreeR code → number)
    std::vector<std::pair<std::string, float>> code_to_number;

    /// @brief Parse a specification line into an Entry.
    ///
    /// Expected format:
    /// - `cif_tag mtz_label col_type dataset_id`
    /// - `cif_tag mtz_label col_type dataset_id code1=val1,code2=val2`
    ///
    /// @param line Specification line to parse
    /// @throws gemmi::fail if format is invalid
    Entry(const std::string& line) {
      std::vector<std::string> tokens;
      tokens.reserve(4);
      split_str_into_multi(line, " \t\r\n", tokens);
      if (tokens.size() != 4 && tokens.size() != 5)
        fail("line should have 4 or 5 words: " + line);
      if (tokens[2].size() != 1 || tokens[3].size() != 1 ||
          (tokens[3][0] != '0' && tokens[3][0] != '1'))
        fail("incorrect line: " + line);
      refln_tag = tokens[0];
      col_label = tokens[1];
      col_type = tokens[2][0];
      dataset_id = tokens[3][0] - '0';
      // for compatibility with older spec
      if (col_type == 's' && tokens.size() == 4) {
        col_type = 'I';
        tokens.push_back("o=1,f=0");
      }
      if (tokens.size() == 5) {
        std::vector<std::string> items = split_str(tokens[4], ',');
        code_to_number.reserve(items.size());
        for (const std::string& item : items) {
          size_t pos = item.find('=');
          if (pos == std::string::npos)
            fail("wrong mapping (", item, ") in: ", line);
          float f;
          auto result = fast_float::from_chars(item.c_str() + pos + 1,
                                               item.c_str() + item.size(), f);
          if (result.ec != std::errc())
            fail("failed to parse value in ", item, " in: ", line);
          code_to_number.emplace_back(item.substr(0, pos), f);
        }
      }
    }

    /// @brief Translate a categorical value to its numeric equivalent.
    ///
    /// Uses code_to_number mappings to convert coded values (e.g., 'o', 'f')
    /// to numeric equivalents (e.g., 1.0, 0.0 for FreeR flags).
    ///
    /// @param v The coded value to translate
    /// @return Translated number, or NAN if no mapping found
    float translate_code_to_number(const std::string& v) const {
      if (v.size() == 1) {
        for (const auto& c2n : code_to_number)
          if (c2n.first.size() == 1 && c2n.first[0] == v[0])
            return c2n.second;
      } else {
        std::string s = cif::as_string(v);
        for (const auto& c2n : code_to_number)
          if (c2n.first == s)
            return c2n.second;
      }
      return NAN;
    }
  };

  bool force_unmerged = false;         ///< If true, treat all data as unmerged
  std::string title;                   ///< Title to set in output MTZ file
  /// Historical entries to include in MTZ history; defaults to version line
  std::vector<std::string> history = { "From gemmi-cif2mtz " GEMMI_VERSION };
  double wavelength = NAN;             ///< Override wavelength (NAN = auto-detect)
  /// Custom column specification lines; if empty, uses default_spec()
  std::vector<std::string> spec_lines;

  /// @brief Convert a single mmCIF reflection block to MTZ format.
  ///
  /// Maps CIF _refln columns to MTZ columns using the specification (custom or default).
  /// Handles merged and unmerged data differently:
  ///
  /// **Merged data:** Creates a single dataset with wavelength from ReflnBlock.
  ///
  /// **Unmerged data:** Extracts diffrn_id and pdbx_image_id to create BATCH column,
  /// creates a dataset per crystal, and uses UnmergedHklMover to put HKLs into ASU.
  /// The wavelength of a sweep is the one from the sweep tables (_diffrn_radiation and
  /// _diffrn_radiation_wavelength) or, if absent, the wavelength from ReflnBlock.
  ///
  /// The `wavelength` property, if set, overrides wavelengths from the file.
  ///
  /// Missing values ('.' in CIF) become NAN in MTZ. The M/ISYM and BATCH columns
  /// are automatically added for unmerged data.
  ///
  /// @param rb Reflection block with parsed _refln loop
  /// @param logger Logger for informational and error messages
  /// @return MTZ structure with data, columns, and metadata
  /// @throws gemmi::fail if required tags (index_h/k/l, data columns) are missing
  Mtz convert_block_to_mtz(const ReflnBlock& rb, Logger& logger) const {
    Mtz mtz;
    mtz.title = title.empty() ? "Converted from mmCIF block " + rb.block.name : title;
    if (!history.empty()) {
      mtz.history.reserve(mtz.history.size() + history.size());
      mtz.history.insert(mtz.history.end(), history.begin(), history.end());
    }
    mtz.cell = rb.cell;
    mtz.spacegroup = rb.spacegroup;
    mtz.add_dataset("HKL_base");

    const cif::Loop* loop = rb.refln_loop ? rb.refln_loop : rb.diffrn_refln_loop;
    if (!loop)
      fail("_refln category not found in mmCIF block: " + rb.block.name);
    bool unmerged = force_unmerged || !rb.refln_loop;

    if (!unmerged) {
      Mtz::Dataset& ds = mtz.add_dataset("unknown");
      if (!std::isnan(wavelength))
        ds.wavelength = wavelength;
      else if (rb.wavelength_count > 1)
        logger.note("ignoring wavelengths, ", rb.wavelength_count,
                    " are present in block ", rb.block.name, '.');
      else
        ds.wavelength = rb.wavelength;
    }

    logger.level<7>("Searching tags with known MTZ equivalents ...");
    std::vector<int> indices;
    std::vector<const Entry*> entries;  // used for code_to_number only
    std::string tag = loop->tags[0];
    const size_t tag_offset = rb.tag_offset();
    // NOLINTNEXTLINE(readability-suspicious-call-argument): clang-tidy finds npos suspicious
    auto set_tag = [&](const std::string& t) { tag.replace(tag_offset, std::string::npos, t); };

    std::vector<Entry> spec_entries;
    if (!spec_lines.empty()) {
      spec_entries.reserve(spec_lines.size());
      for (const std::string& line : spec_lines)
        spec_entries.emplace_back(line);
    } else {
      const char** line = default_spec(!unmerged);
      for (; *line != nullptr; ++line)
        spec_entries.emplace_back(*line);
    }

    // always start with H, K, L
    set_tag("index_h");
    for (char c : {'h', 'k', 'l'}) {
      tag.back() = c;
      int index = loop->find_tag(tag);
      if (index == -1)
        fail("Miller index tag not found: " + tag);
      indices.push_back(index);
      entries.push_back(nullptr);
      auto col = mtz.columns.emplace(mtz.columns.end());
      col->dataset_id = 0;
      col->type = 'H';
      col->label = alpha_up(c);
    }

    // M/ISYM and BATCH
    if (unmerged) {
      auto col = mtz.columns.emplace(mtz.columns.end());
      col->dataset_id = 0;
      col->type = 'Y';
      col->label = "M/ISYM";

      col = mtz.columns.emplace(mtz.columns.end());
      col->dataset_id = 0;
      col->type = 'B';
      col->label = "BATCH";
    }

    // other columns according to the spec
    bool column_added = false;
    for (const Entry& entry : spec_entries) {
      set_tag(entry.refln_tag);
      int index = loop->find_tag(tag);
      if (index == -1)
        continue;
      if (mtz.column_with_label(entry.col_label))
        continue;
      column_added = true;
      indices.push_back(index);
      entries.push_back(entry.code_to_number.empty() ? nullptr : &entry);
      auto col = mtz.columns.emplace(mtz.columns.end());
      // dataset_id is meaningless in unmerged MTZ files
      col->dataset_id = unmerged ? 0 : entry.dataset_id;
      col->type = entry.col_type;
      col->label = entry.col_label;
      logger.level<7>("  ", tag, " -> ", col->label);
    }
    if (!column_added)
      fail(force_unmerged ? "Unmerged d" : "D", "ata not found in block ", rb.block.name);

    for (size_t i = 0; i != mtz.columns.size(); ++i) {
      mtz.columns[i].parent = &mtz;
      mtz.columns[i].idx = i;
    }
    mtz.nreflections = (int) loop->length();

    std::unique_ptr<UnmergedHklMover> hkl_mover;
    struct BatchInfo {
      int sweep_id;
      int frame_id;
    };
    std::vector<BatchInfo> batch_nums;
    if (unmerged) {
      hkl_mover.reset(new UnmergedHklMover(mtz.spacegroup));
      set_tag("diffrn_id");
      int sweep_id_index = loop->find_tag(tag);
      if (sweep_id_index == -1)
        logger.level<7>("No diffrn_id. Assuming a single sweep.");
      set_tag("pdbx_image_id");
      int image_id_index = loop->find_tag(tag);
      if (logger.threshold >= 7) {
        if (image_id_index == -1)
          logger.mesg("No pdbx_image_id, setting BATCH to a dummy value.");
        else
          logger.mesg("  ", tag, " & diffrn_id -> BATCH");
      }
      struct SweepInfo {
        std::set<int> frame_ids;
        int offset;
        float wavelength = 0.f;
        std::string crystal_id = "unknown";
        int dataset_id;
      };
      std::map<int, SweepInfo> sweeps;
      cif::Block& block = const_cast<cif::Block&>(rb.block);
      cif::Table tab_w0 = block.find("_diffrn.", {"id", "crystal_id"});
      cif::Table tab_w1 = block.find("_diffrn_radiation.",
                                     {"diffrn_id", "wavelength_id"});
      cif::Table tab_w2 = block.find("_diffrn_radiation_wavelength.",
                                     {"id", "wavelength"});
      // store sweep and frame numbers corresponding to reflections
      batch_nums.reserve(loop->length());
      for (size_t i = 0; i < loop->values.size(); i += loop->tags.size()) {
        int sweep_id = 1;
        if (sweep_id_index >= 0)
          sweep_id = cif::as_int(loop->values[i + sweep_id_index], 1);
        int frame = 1;
        if (image_id_index >= 0) {
          double d = cif::as_number(loop->values[i + image_id_index], 1.);
          frame = (int) std::ceil(d);
        }
        batch_nums.push_back({sweep_id, frame});
        if (frame >= 0) {
          SweepInfo& sweep = sweeps[sweep_id];
          // if new sweep was added - try to set crystal_id and wavelength
          if (sweep.frame_ids.empty() && sweep_id_index >= 0) {
            const std::string& sweep_str = loop->values[i + sweep_id_index];
            try {
              sweep.crystal_id = tab_w0.find_row(sweep_str).str(1);
            } catch(std::exception&) {}
            try {
              const std::string& wave_id = tab_w1.find_row(sweep_str)[1];
              const std::string& wavelen = tab_w2.find_row(wave_id)[1];
              sweep.wavelength = (float) cif::as_number(wavelen, 0.);
            } catch(std::exception&) {}
          }
          sweep.frame_ids.insert(frame);
        }
      }
      for (auto& sweep_pair : sweeps) {
        SweepInfo& si = sweep_pair.second;
        if (!std::isnan(wavelength))
          si.wavelength = (float) wavelength;
        else if (si.wavelength == 0.f && rb.wavelength > 0)
          si.wavelength = (float) rb.wavelength;
      }

      // add datasets and set SweepInfo::dataset_id
      for (auto& sweep_pair : sweeps) {
        SweepInfo& si = sweep_pair.second;
        Mtz::Dataset* ds = mtz.dataset_with_name(si.crystal_id);
        if (ds == nullptr) {
          ds = &mtz.add_dataset(si.crystal_id);
          // both crystal name and dataset name are set to crystal_id
          ds->project_name = "unknown";
          ds->wavelength = si.wavelength;
        }
        si.dataset_id = ds->id;
      }

      // determine offset that makes frame numbers unique
      int cap = 0;
      for (auto& it : sweeps) {
        it.second.offset = cap;
        cap += *--it.second.frame_ids.end() + 1100;
        cap -= cap % 1000;
      }
      // add offset to BatchInfo::frame_id
      for (BatchInfo& p : batch_nums)
        if (p.sweep_id >= 0 && p.frame_id >= 0)
          p.frame_id += sweeps.at(p.sweep_id).offset;

      // add MTZ batches
      for (const auto& sweep_pair : sweeps) {
        const SweepInfo& sweep_info = sweep_pair.second;
        Mtz::Batch batch;
        batch.set_dataset_id(sweep_info.dataset_id);
        batch.set_cell(mtz.cell);
        batch.set_wavelength(sweep_info.wavelength);
        // FIXME should we set more properties in BATCH header?
        int min_frame = *sweep_info.frame_ids.begin();
        int max_frame = *--sweep_info.frame_ids.end();
        if (2 * sweep_info.frame_ids.size() > size_t(max_frame - min_frame)) {
          // probably consecutive range, even if some frames are missing
          for (int n = min_frame; n <= max_frame; ++n) {
            batch.number = n + sweep_info.offset;
            mtz.batches.push_back(batch);
          }
        } else {
          for (int n : sweep_info.frame_ids) {
            batch.number = n + sweep_info.offset;
            mtz.batches.push_back(batch);
          }
        }
      }
    }  // - if (unmerged)

    // fill in the data
    mtz.data.resize(mtz.columns.size() * mtz.nreflections);
    size_t k = 0, row = 0;
    for (size_t i = 0; i < loop->values.size(); i += loop->tags.size()) {
      if (unmerged) {
        std::array<int, 3> hkl;
        for (size_t ii = 0; ii != 3; ++ii)
          hkl[ii] = cif::as_int(loop->values[i + indices[ii]]);
        int isym = hkl_mover->move_to_asu(hkl);
        for (size_t j = 0; j != 3; ++j)
          mtz.data[k++] = (float) hkl[j];
        mtz.data[k++] = (float) isym;
        mtz.data[k++] = batch_nums.empty() ? 1.f : (float) batch_nums[row++].frame_id;
      } else {
        for (size_t j = 0; j != 3; ++j)
          mtz.data[k++] = (float) cif::as_int(loop->values[i + indices[j]]);
      }
      for (size_t j = 3; j != indices.size(); ++j) {
        const std::string& v = loop->values[i + indices[j]];
        if (cif::is_null(v)) {
          mtz.data[k] = (float) NAN;
        } else if (entries[j] != nullptr) {
          mtz.data[k] = entries[j]->translate_code_to_number(v);
        } else {
          mtz.data[k] = (float) cif::as_number(v);
          if (std::isnan(mtz.data[k]))
            logger.mesg("Value #", i + indices[j], " in the loop is not a number: ", v);
        }
        ++k;
      }
    }
    return mtz;
  }

  /// @brief Auto-detect data type and convert with optional transformation.
  ///
  /// Performs intelligent detection and conversion:
  ///
  /// **Mode 'f' (fix old-style anomalous):** If the block contains old-style
  /// anomalous data, transforms it to modern pdbx_F_plus/minus format before conversion.
  ///
  /// **Mode 'a' (auto-detect anomalous):** After conversion, analyzes the unique
  /// HKLs under symmetry to detect if data is actually anomalous or unmerged despite
  /// initial classification. Old-style anomalous data is transcribed and converted
  /// again; old-style intensities with repeated observations (see
  /// has_repeated_observations()) are converted as unmerged.
  /// Otherwise, if HKLs are not unique, a warning is logged.
  ///
  /// **Other modes:** Performs conversion as-is without transformation.
  ///
  /// @param rb Reflection block (modified in-place if transformation occurs)
  /// @param logger Logger for notes and errors
  /// @param mode Conversion mode: 'f'=fix old anomalous, 'a'=auto-detect, other=no transform
  /// @return Converted MTZ structure
  Mtz auto_convert_block_to_mtz(ReflnBlock& rb, Logger& logger, char mode) const {
    if (mode == 'f' && possible_old_style(rb, DataType::Anomalous))
      *rb.refln_loop = transcript_old_anomalous_to_standard(*rb.refln_loop, rb.spacegroup);
    Mtz mtz = convert_block_to_mtz(rb, logger);
    if (mtz.is_merged() && mode == 'a') {
      auto type_unique = check_data_type_under_symmetry(MtzDataProxy{mtz});
      if (type_unique.first == DataType::Anomalous) {
        if (possible_old_style(rb, DataType::Anomalous)) {
          logger.note("data in ", rb.block.name,
                      " is read as \"old-style\" anomalous (", rb.refln_loop->length(),
                      " -> ", type_unique.second, " rows).");
          *rb.refln_loop = transcript_old_anomalous_to_standard(*rb.refln_loop,
                                                                rb.spacegroup);
          // this is rare, so it's OK to run the conversion twice
          mtz = convert_block_to_mtz(rb, logger);
        } else {
          logger.err("in ", rb.block.name, ", out of ",
                     rb.refln_loop->length(), " HKLs, only ", type_unique.second,
                     " are unique under symmetry; the rest are equivalent to Friedel mates");
        }
      } else if (type_unique.first == DataType::Unmerged) {
        bool maybe_unmerged = possible_old_style(rb, DataType::Unmerged) &&
                              rb.refln_loop->has_tag("_refln.intensity_meas");
        if (maybe_unmerged && has_repeated_observations(*rb.refln_loop, rb.spacegroup)) {
          logger.note("data in ", rb.block.name, " is read as unmerged (",
                      rb.refln_loop->length(), " HKLs, ", type_unique.second,
                      " unique under symmetry).");
          CifToMtz unmerged_conv = *this;
          unmerged_conv.force_unmerged = true;
          mtz = unmerged_conv.convert_block_to_mtz(rb, logger);
        } else {
          logger.err("in ", rb.block.name, ", out of ",
                     rb.refln_loop->length(), " HKLs, only ", type_unique.second,
                     " are unique under symmetry");
          if (maybe_unmerged)
            logger.mesg("Possibly unmerged data - you may use option --refln-to=unmerged");
        }
      }
    }
    return mtz;
  }

private:
  /// @brief Convert _refln.status code to FreeR_flag value.
  ///
  /// Maps status codes to numeric equivalents:
  /// - 'o' or quoted 'o' → 1.0 (observed/working set)
  /// - 'f' or quoted 'f' → 0.0 (free set)
  /// - other → NAN
  ///
  /// @param str Status code string from CIF
  /// @return Numeric flag value (1.0, 0.0, or NAN)
  static float status_to_freeflag(const std::string& str) {
    char c = str[0];
    if (c == '\'' || c == '"')
      c = str[1];
    if (c == 'o')
      return 1.f;
    if (c == 'f')
      return 0.f;
    return NAN;
  }
};

} // namespace gemmi
#endif
