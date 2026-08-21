#pragma once

#include "gnuprop/data/table.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace gnuprop::data {

// A generator writes one table per process, holding every photon-field
// component side by side because they share the whole integration. A consumer
// wants the opposite: one table for the radiation field it has chosen, named so
// that the choice is visible without opening the file. These functions perform
// that regrouping.
//
// No physics is recomputed here: the values are the generator's own. The only
// arithmetic is the CMB + EBL sum, which is exact because every quantity this
// project tabulates is a linear functional of the target photon density.

// One published table, ready to be written next to its siblings.
struct PublishedTable {
  // file name without extension, e.g.
  // photopion-continuous-loss_proton_CMB_Dominguez2011
  std::string stem;
  // radiation-field label alone, e.g. CMB_Dominguez2011
  std::string label;
  // the label in words, e.g. "CMB + Dominguez et al. 2011 fiducial EBL (summed)"
  std::string description;
  // the tabulated quantity in words, from the schema
  std::string quantity;
  // machine-readable identity duplicated in the table metadata
  std::string quantity_id;
  std::string projectile;
  std::string secondary;
  Table table;
};

// Split a master table into one scalar table per physical quantity and
// radiation field, appending the CMB + EBL sums that the generator did not
// already tabulate.
//
// `source_name` is recorded in each published table's source_table metadata.
// Throws std::invalid_argument if the schema is unknown, if a field name does
// not end in a photon-field component, or if a photopion table carries an
// unlabelled EBL component.
std::vector<PublishedTable> publish_tables(const Table& master,
                                           const std::string& source_name);

// The sidecar text describing one published table: axes, units, node counts,
// value ranges and the full provenance metadata.
std::string describe_published_table(const PublishedTable& published,
                                     std::uintmax_t byte_count);

// The README.md index of a whole published directory.
std::string describe_published_directory(
    const std::vector<PublishedTable>& published,
    const std::vector<std::uintmax_t>& byte_counts);

} // namespace gnuprop::data
