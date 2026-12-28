// SEQADV (mmCIF _struct_ref_seq_dif) alignment IDs must survive when
// deduplicate_entities() merges two identical polymer entities (#487).
#include "doctest.h"

#include <gemmi/read_cif.hpp>
#include <gemmi/mmcif.hpp>
#include <gemmi/polyheur.hpp>
#include <gemmi/to_mmcif.hpp>

namespace cif = gemmi::cif;

namespace {

const char* DEDUPLICATE_SEQADV_ENTITIES = R"SEQADV(data_seqadv_dedup
_entry.id TEST
loop_
_entity.id
_entity.type
1 polymer
2 polymer
loop_
_entity_poly.entity_id
_entity_poly.type
1 "polypeptide(L)"
2 "polypeptide(L)"
loop_
_entity_poly_seq.entity_id
_entity_poly_seq.num
_entity_poly_seq.mon_id
1 1 GLY
2 1 GLY
loop_
_struct_asym.id
_struct_asym.entity_id
A 1
B 2
loop_
_struct_ref.id
_struct_ref.entity_id
_struct_ref.db_name
_struct_ref.db_code
_struct_ref.pdbx_db_accession
_struct_ref.pdbx_db_isoform
1 1 TEST UNIPROT UNIP00001 .
2 2 TEST UNIPROT UNIP00001 .
loop_
_struct_ref_seq.align_id
_struct_ref_seq.ref_id
_struct_ref_seq.pdbx_PDB_id_code
_struct_ref_seq.pdbx_strand_id
_struct_ref_seq.seq_align_beg
_struct_ref_seq.pdbx_seq_align_beg_ins_code
_struct_ref_seq.seq_align_end
_struct_ref_seq.pdbx_seq_align_end_ins_code
_struct_ref_seq.pdbx_db_accession
_struct_ref_seq.db_align_beg
_struct_ref_seq.pdbx_db_align_beg_ins_code
_struct_ref_seq.db_align_end
_struct_ref_seq.pdbx_db_align_end_ins_code
_struct_ref_seq.pdbx_auth_seq_align_beg
_struct_ref_seq.pdbx_auth_seq_align_end
1 1 TEST A 1 ? 1 ? UNIP00001 1 ? 1 ? 1 1
2 2 TEST B 1 ? 1 ? UNIP00001 1 ? 1 ? 1 1
loop_
_struct_ref_seq_dif.align_id
_struct_ref_seq_dif.pdbx_pdb_id_code
_struct_ref_seq_dif.mon_id
_struct_ref_seq_dif.pdbx_pdb_strand_id
_struct_ref_seq_dif.seq_num
_struct_ref_seq_dif.pdbx_pdb_ins_code
_struct_ref_seq_dif.pdbx_seq_db_name
_struct_ref_seq_dif.pdbx_seq_db_accession_code
_struct_ref_seq_dif.db_mon_id
_struct_ref_seq_dif.pdbx_seq_db_seq_num
_struct_ref_seq_dif.details
_struct_ref_seq_dif.pdbx_auth_seq_num
_struct_ref_seq_dif.pdbx_ordinal
1 TEST GLY A 1 ? TEST UNIP00001 GLY 1 "note A" 1 1
2 TEST GLY B 1 ? TEST UNIP00001 GLY 1 "note B" 1 2
)SEQADV";

}  // anonymous namespace

TEST_CASE("SEQADV alignment IDs after deduplicate_entities") {
  cif::Document doc = cif::read_string(DEDUPLICATE_SEQADV_ENTITIES);
  gemmi::Structure st = gemmi::make_structure_from_block(doc.blocks[0]);
  CHECK_EQ(st.entities.size(), 2);
  CHECK_EQ(st.seqadv.size(), 2);
  CHECK_EQ(st.entities[0].dbrefs[0].align_ids.size(), 1);
  CHECK_EQ(st.entities[1].dbrefs[0].align_ids.size(), 1);

  // The two entities have the same sequence and DB references, so
  // setup_entities() -> deduplicate_entities() merges them.
  gemmi::setup_entities(st);
  CHECK_EQ(st.entities.size(), 1);
  CHECK_EQ(st.entities[0].subchains.size(), 2);
  CHECK_EQ(st.entities[0].dbrefs.size(), 1);
  CHECK_EQ(st.entities[0].dbrefs[0].align_ids.size(), 2);

  cif::Document out = gemmi::make_mmcif_document(st);
  cif::Block& block = out.blocks[0];
  cif::Column ref_ids = block.find_values("_struct_ref_seq.align_id");
  cif::Column ref_strands = block.find_values("_struct_ref_seq.pdbx_strand_id");
  cif::Column adv_ids = block.find_values("_struct_ref_seq_dif.align_id");
  cif::Column adv_strands = block.find_values("_struct_ref_seq_dif.pdbx_pdb_strand_id");
  CHECK_EQ(ref_ids.length(), 2);
  CHECK_EQ(ref_strands.length(), 2);
  CHECK_EQ(adv_ids.length(), 2);
  CHECK_EQ(adv_strands.length(), 2);
  // No SEQADV row may refer to an align_id missing from _struct_ref_seq
  // and each row must keep the strand of its alignment.
  for (int i = 0; i != adv_ids.length(); ++i) {
    std::string id = adv_ids.str(i);
    CHECK(id.size() != 0);
    CHECK(id != std::string("?"));
    int found = -1;
    for (int j = 0; j != ref_ids.length(); ++j)
      if (ref_ids.str(j) == id)
        found = j;
    CHECK(found != -1);
    if (found != -1)
      CHECK_EQ(ref_strands.str(found), adv_strands.str(i));
  }
  CHECK_EQ(adv_ids.str(0), "1");
  CHECK_EQ(adv_strands.str(0), "A");
  CHECK_EQ(adv_ids.str(1), "2");
  CHECK_EQ(adv_strands.str(1), "B");
  CHECK_EQ(ref_ids.str(0), "1");
  CHECK_EQ(ref_strands.str(0), "A");
  CHECK_EQ(ref_ids.str(1), "2");
  CHECK_EQ(ref_strands.str(1), "B");
}
