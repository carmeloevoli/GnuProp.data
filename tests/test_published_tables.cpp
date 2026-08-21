#include "test_support.hpp"

#include "gnuprop/data/published_tables.hpp"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <vector>

using gnuprop::data::Axis;
using gnuprop::data::AxisScale;
using gnuprop::data::Field;
using gnuprop::data::PublishedTable;
using gnuprop::data::Table;

namespace {

const PublishedTable &find(const std::vector<PublishedTable> &published,
                           const std::string &stem) {
  const auto entry =
      std::find_if(published.begin(), published.end(),
                   [&stem](const PublishedTable &table) {
                     return table.stem == stem;
                   });
  check(entry != published.end(), "no published table named " + stem);
  return *entry;
}

bool has_label(const std::vector<PublishedTable> &published,
               const std::string &label) {
  return std::any_of(published.begin(), published.end(),
                     [&label](const PublishedTable &table) {
                       return table.label == label;
                     });
}

std::vector<Axis> two_axes() {
  return {Axis("proton_energy", "eV", AxisScale::logarithmic, {1.0e15, 1.0e20}),
          Axis("redshift", "1", AxisScale::linear, {0.0, 1.0, 2.0})};
}

// A pair-production master: one field per photon field, no precomputed sum.
Table pair_master() {
  return Table(two_axes(),
               {Field("proton_beta_cmb", "s^-1", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}),
                Field("proton_beta_saldana2021", "s^-1",
                      {0.1, 0.2, 0.3, 0.4, 0.5, 0.6}),
                Field("proton_beta_dominguez2011", "s^-1",
                      {0.01, 0.02, 0.03, 0.04, 0.05, 0.06})},
               {{"schema", "proton-pair-production-continuous-loss-v1"},
                {"cmb_source", "Fixsen 2009"},
                {"cmb_numerical_support", "truncated at 100 kT"},
                {"saldana2021_source", "Saldana-Lopez et al. 2021"},
                {"dominguez2011_source", "Dominguez et al. 2011"}});
}

// A photopion master: one EBL model named generically, and its own sum field.
Table photopion_master(const std::string &ebl_model) {
  return Table(
      {Axis("nucleon_energy", "eV", AxisScale::logarithmic, {1.0e15, 1.0e20}),
       Axis("redshift", "1", AxisScale::linear, {0.0, 1.0, 2.0})},
      {Field("proton_beta_cmb", "s^-1", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}),
       Field("proton_beta_ebl", "s^-1", {0.1, 0.2, 0.3, 0.4, 0.5, 0.6}),
       Field("proton_beta_total", "s^-1", {1.1, 2.2, 3.3, 4.4, 5.5, 6.6}),
       Field("neutron_beta_cmb", "s^-1", {2.0, 3.0, 4.0, 5.0, 6.0, 7.0}),
       Field("neutron_beta_ebl", "s^-1", {0.2, 0.3, 0.4, 0.5, 0.6, 0.7}),
       Field("neutron_beta_total", "s^-1", {2.2, 3.3, 4.4, 5.5, 6.6, 7.7})},
      {{"schema", "photopion-continuous-loss-v1"},
       {"ebl_model", ebl_model},
       {"ebl_source", "the selected model"},
       {"ebl_density_convention", "physical density"},
       {"cmb_source", "Fixsen 2009"}});
}

Table gamma_master() {
  return Table(
      {Axis("observed_gamma_energy", "eV", AxisScale::logarithmic,
            {1.0e15, 1.0e20}),
       Axis("source_redshift", "1", AxisScale::linear, {0.0, 1.0, 2.0})},
      {Field("tau_cmb", "1", {1.0, 2.0, 3.0, 4.0, 5.0, 6.0}),
       Field("tau_saldana2021", "1", {0.1, 0.2, 0.3, 0.4, 0.5, 0.6}),
       Field("tau_dominguez2011", "1",
             {0.01, 0.02, 0.03, 0.04, 0.05, 0.06}),
       Field("tau_nitu2021", "1",
             {0.001, 0.002, 0.003, 0.004, 0.005, 0.006})},
      {{"schema", "gamma-gamma-optical-depth-v2"},
       {"cmb_source", "Fixsen 2009"},
       {"saldana2021_source", "Saldana-Lopez et al. 2021"},
       {"dominguez2011_source", "Dominguez et al. 2011"},
       {"nitu2021_source", "Nitu et al. 2021"}});
}

Table gamma_pair_master() {
  return Table(
      {Axis("redshift", "1", AxisScale::linear, {0.0, 1.0}),
       Axis("symmetric_lepton_energy_fraction", "1",
            AxisScale::logarithmic, {1.0e-4, 0.5}),
       Axis("gamma_energy", "eV", AxisScale::logarithmic,
            {1.0e14, 1.0e20})},
      {Field("electron_positron_rate_cmb", "s^-1",
             {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0}),
       Field("electron_positron_rate_saldana2021", "s^-1",
             {0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8}),
       Field("electron_positron_rate_dominguez2011", "s^-1",
             {0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08}),
       Field("electron_positron_rate_nitu2021", "s^-1",
             {0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008})},
      {{"schema", "gamma-gamma-pair-production-rate-v1"},
       {"rate_convention",
        "local proper-time rate; electron and positron multiplicity included"},
       {"cmb_source", "Fixsen 2009"},
       {"saldana2021_source", "Saldana-Lopez et al. 2021"},
       {"dominguez2011_source", "Dominguez et al. 2011"},
       {"nitu2021_source", "Nitu et al. 2021"}});
}

Table inverse_compton_master() {
  return Table(
      {Axis("local_lepton_energy", "eV", AxisScale::logarithmic,
            {1.0e9, 1.0e12}),
       Axis("redshift", "1", AxisScale::linear, {0.0, 1.0})},
      {Field("lepton_absorption_rate_cmb", "s^-1", {1.0, 2.0, 3.0, 4.0}),
       Field("lepton_absorption_rate_saldana2021", "s^-1",
             {0.1, 0.2, 0.3, 0.4}),
       Field("lepton_absorption_rate_dominguez2011", "s^-1",
             {0.01, 0.02, 0.03, 0.04}),
       Field("lepton_absorption_rate_nitu2021", "s^-1",
             {0.001, 0.002, 0.003, 0.004})},
      {{"schema", "inverse-compton-absorption-rate-v1"},
       {"rate_convention",
        "local proper-time destruction rate per lepton; no dt/dz factor"},
       {"particle_convention",
        "same rate for electron, positron, or their summed distribution; no "
        "factor two"},
       {"cmb_source", "Fixsen 2009"},
       {"saldana2021_source", "Saldana-Lopez et al. 2021"},
       {"dominguez2011_source", "Dominguez et al. 2011"},
       {"nitu2021_source", "Nitu et al. 2021"}});
}

Table inverse_compton_secondary_master() {
  return Table(
      {Axis("redshift", "1", AxisScale::linear, {0.0, 1.0}),
       Axis("energy_transfer_odds", "1", AxisScale::logarithmic,
            {1.0e-4, 1.0e4}),
       Axis("parent_lepton_energy", "eV", AxisScale::logarithmic,
            {1.0e9, 1.0e12})},
      {Field("gamma_rate_cmb", "s^-1", {1, 2, 3, 4, 5, 6, 7, 8}),
       Field("lepton_rate_cmb", "s^-1", {2, 3, 4, 5, 6, 7, 8, 9}),
       Field("gamma_rate_saldana2021", "s^-1",
             {.1, .2, .3, .4, .5, .6, .7, .8}),
       Field("lepton_rate_saldana2021", "s^-1",
             {.2, .3, .4, .5, .6, .7, .8, .9}),
       Field("gamma_rate_dominguez2011", "s^-1",
             {.01, .02, .03, .04, .05, .06, .07, .08}),
       Field("lepton_rate_dominguez2011", "s^-1",
             {.02, .03, .04, .05, .06, .07, .08, .09}),
       Field("gamma_rate_nitu2021", "s^-1",
             {.001, .002, .003, .004, .005, .006, .007, .008}),
       Field("lepton_rate_nitu2021", "s^-1",
             {.002, .003, .004, .005, .006, .007, .008, .009})},
      {{"schema", "inverse-compton-secondary-production-rate-v1"},
       {"rate_convention",
        "local proper-time rate per incident lepton; one photon and one "
        "charge-preserving outgoing lepton per scattering"},
       {"particle_convention",
        "same kernel for electron, positron, or their summed distribution; no "
        "factor two"},
       {"transfer_definition", "o=y/(1-y), 0<y<1"},
       {"gamma_mapping", "y=E_gamma/E_parent"},
       {"lepton_mapping", "y=1-E_lepton_out/E_parent"},
       {"cmb_source", "Fixsen 2009"},
       {"saldana2021_source", "Saldana-Lopez et al. 2021"},
       {"dominguez2011_source", "Dominguez et al. 2011"},
       {"nitu2021_source", "Nitu et al. 2021"}});
}

std::string metadata(const Table &table, const std::string &key) {
  const auto entry = table.metadata().find(key);
  return entry == table.metadata().end() ? std::string() : entry->second;
}

void test_pair_production_split() {
  const auto published = gnuprop::data::publish_tables(pair_master(), "pair.gpd");

  check(published.size() == 5, "a two-EBL master must publish five tables");
  for (const auto *label : {"CMB", "Saldana2021", "Dominguez2011",
                            "CMB_Saldana2021", "CMB_Dominguez2011"}) {
    check(has_label(published, label),
          std::string("no table for radiation field ") + label);
  }

  const auto &cmb =
      find(published, "proton-pair-production-loss_proton_CMB");
  check(cmb.table.fields().size() == 1,
        "a published table must contain one scalar field");
  check(cmb.table.fields()[0].name() == "value",
        "a published scalar field must be named value");
  check(metadata(cmb.table, "schema") == "scalar-transport-table-v1" &&
            metadata(cmb.table, "source_field") == "proton_beta_cmb" &&
            metadata(cmb.table, "projectile") == "proton" &&
            metadata(cmb.table, "target_photon_field") == "CMB",
        "the scalar table identity is incomplete");
  check(cmb.table.axes().size() == 2 &&
            cmb.table.axes()[0].nodes().size() == 2,
        "the axes are carried over unchanged");
}

void test_sum_is_exact() {
  const auto published = gnuprop::data::publish_tables(pair_master(), "pair.gpd");
  const auto &cmb =
      find(published, "proton-pair-production-loss_proton_CMB")
          .table.fields()[0].values();
  const auto &ebl =
      find(published, "proton-pair-production-loss_proton_Saldana2021")
          .table.fields()[0].values();
  const auto &sum =
      find(published,
           "proton-pair-production-loss_proton_CMB_Saldana2021")
          .table.fields()[0];

  check(sum.name() == "value", "a computed sum is not a scalar value field");
  check(sum.values().size() == cmb.size(), "the sum has the wrong size");
  for (std::size_t cell = 0; cell < sum.values().size(); ++cell) {
    check(sum.values()[cell] == cmb[cell] + ebl[cell],
          "the published sum is not the sum of its components");
  }
}

void test_metadata_is_pruned() {
  const auto published = gnuprop::data::publish_tables(pair_master(), "pair.gpd");

  const auto &cmb =
      find(published, "proton-pair-production-loss_proton_CMB").table;
  check(metadata(cmb, "saldana2021_source").empty() &&
            metadata(cmb, "dominguez2011_source").empty(),
        "a CMB table must not advertise an EBL source");
  check(!metadata(cmb, "cmb_source").empty(),
        "a CMB table must keep its own provenance");
  check(metadata(cmb, "radiation_field") == "CMB",
        "the radiation field must be recorded in the metadata");
  check(metadata(cmb, "source_table") == "pair.gpd",
        "the master file name must be recorded");

  const auto &ebl =
      find(published, "proton-pair-production-loss_proton_Saldana2021").table;
  check(metadata(ebl, "cmb_source").empty() &&
            metadata(ebl, "cmb_numerical_support").empty(),
        "an EBL-only table must not advertise the CMB");
  check(metadata(ebl, "dominguez2011_source").empty(),
        "a table must not advertise the EBL model it does not hold");
  check(!metadata(ebl, "saldana2021_source").empty(),
        "an EBL table must keep its own provenance");

  const auto &sum =
      find(published,
           "proton-pair-production-loss_proton_CMB_Dominguez2011").table;
  check(!metadata(sum, "cmb_source").empty() &&
            !metadata(sum, "dominguez2011_source").empty(),
        "a sum keeps the provenance of both components");
  check(metadata(sum, "saldana2021_source").empty(),
        "a sum must not advertise the other EBL model");
  check(metadata(sum, "combination").find("already the CMB + EBL sum") !=
            std::string::npos,
        "a sum must say that it is one");
}

void test_photopion_uses_its_declared_model() {
  const auto published =
      gnuprop::data::publish_tables(photopion_master("dominguez2011"), "pp.gpd");

  check(published.size() == 6,
        "a photopion master must publish three targets for two projectiles");
  check(has_label(published, "Dominguez2011"),
        "the generic 'ebl' component must be named after the declared model");
  check(has_label(published, "CMB_Dominguez2011"),
        "the generic 'total' component must be named as the sum it is");

  const auto &proton =
      find(published,
           "photopion-continuous-loss_proton_CMB_Dominguez2011").table;
  const auto &neutron =
      find(published,
           "photopion-continuous-loss_neutron_CMB_Dominguez2011").table;
  check(proton.fields().size() == 1 && neutron.fields().size() == 1,
        "the two nucleons must be published separately");
  check(metadata(proton, "projectile") == "proton" &&
            metadata(neutron, "projectile") == "neutron",
        "published photopion projectiles are not explicit");
  // the generator already tabulated the sum, so it must not be recomputed
  check(proton.fields()[0].values()[0] == 1.1,
        "a tabulated sum must be taken from the master, not recomputed");

  const auto &saldana =
      gnuprop::data::publish_tables(photopion_master("saldana2021"), "pp.gpd");
  check(has_label(saldana, "Saldana2021") &&
            has_label(saldana, "CMB_Saldana2021"),
        "the same schema must follow whichever model it declares");
}

void test_radio_background_combinations() {
  const auto published =
      gnuprop::data::publish_tables(gamma_master(), "gamma.gpd");
  check(published.size() == 9,
        "a gamma master with Nitu2021 must publish nine target variants");
  for (const auto *label :
       {"Nitu2021", "CMB_Nitu2021", "CMB_Saldana2021_Nitu2021",
        "CMB_Dominguez2011_Nitu2021"}) {
    check(has_label(published, label),
          std::string("no gamma table for radiation field ") + label);
  }

  const auto &cmb =
      find(published, "gamma-gamma-optical-depth_gamma_CMB")
          .table.fields()[0].values();
  const auto &ebl =
      find(published, "gamma-gamma-optical-depth_gamma_Dominguez2011")
          .table.fields()[0].values();
  const auto &radio =
      find(published, "gamma-gamma-optical-depth_gamma_Nitu2021")
          .table.fields()[0].values();
  const auto &full =
      find(published,
           "gamma-gamma-optical-depth_gamma_CMB_Dominguez2011_Nitu2021")
          .table;
  for (std::size_t cell = 0; cell < full.fields()[0].values().size(); ++cell) {
    check(full.fields()[0].values()[cell] ==
              cmb[cell] + ebl[cell] + radio[cell],
          "the published CMB+EBL+radio sum is not exact");
  }
  check(!metadata(full, "nitu2021_source").empty() &&
            !metadata(full, "dominguez2011_source").empty() &&
            metadata(full, "saldana2021_source").empty(),
        "the full gamma target has incorrect photon-field provenance");
  check(metadata(full, "combination").find("CMB + EBL + radio sum") !=
            std::string::npos,
        "the full gamma target does not identify itself as a complete sum");
}

void test_gamma_pair_production_is_published() {
  const auto published =
      gnuprop::data::publish_tables(gamma_pair_master(), "pairs.gpd");
  check(published.size() == 9,
        "a gamma pair-production master must publish nine target variants");
  const auto &full =
      find(published,
           "gamma-gamma-pair-production_gamma_to_electron-positron_"
           "CMB_Dominguez2011_Nitu2021");
  check(metadata(full.table, "quantity_id") ==
            "gamma_gamma_pair_production_rate" &&
            metadata(full.table, "projectile") == "gamma" &&
            metadata(full.table, "secondary") == "electron_positron",
        "published gamma pair-production identity is incomplete");
  const auto &cmb =
      find(published,
           "gamma-gamma-pair-production_gamma_to_electron-positron_CMB")
          .table.fields()[0].values();
  const auto &ebl =
      find(published,
           "gamma-gamma-pair-production_gamma_to_electron-positron_"
           "Dominguez2011")
          .table.fields()[0].values();
  const auto &radio =
      find(published,
           "gamma-gamma-pair-production_gamma_to_electron-positron_Nitu2021")
          .table.fields()[0].values();
  for (std::size_t cell = 0; cell < cmb.size(); ++cell) {
    check(full.table.fields()[0].values()[cell] ==
              cmb[cell] + ebl[cell] + radio[cell],
          "published gamma pair-production sum is not exact");
  }
}

void test_inverse_compton_absorption_is_published() {
  const auto published =
      gnuprop::data::publish_tables(inverse_compton_master(), "ic.gpd");
  check(published.size() == 9,
        "an inverse-Compton master must publish nine target variants");
  const auto &full =
      find(published, "inverse-compton-absorption-rate_electron-positron_"
                      "CMB_Dominguez2011_Nitu2021");
  check(metadata(full.table, "quantity_id") ==
                "inverse_compton_absorption_rate" &&
            metadata(full.table, "projectile") == "electron_positron" &&
            metadata(full.table, "secondary").empty(),
        "published inverse-Compton identity is incomplete");
  const auto &cmb =
      find(published, "inverse-compton-absorption-rate_electron-positron_CMB")
          .table.fields()[0].values();
  const auto &ebl =
      find(published,
           "inverse-compton-absorption-rate_electron-positron_Dominguez2011")
          .table.fields()[0].values();
  const auto &radio =
      find(published,
           "inverse-compton-absorption-rate_electron-positron_Nitu2021")
          .table.fields()[0].values();
  for (std::size_t cell = 0; cell < cmb.size(); ++cell) {
    check(full.table.fields()[0].values()[cell] ==
              cmb[cell] + ebl[cell] + radio[cell],
          "published inverse-Compton target sum is not exact");
  }
}

void test_inverse_compton_secondaries_are_published() {
  const auto published = gnuprop::data::publish_tables(
      inverse_compton_secondary_master(), "ic-secondary.gpd");
  check(published.size() == 18,
        "inverse-Compton secondaries must publish two identities for nine "
        "targets");
  const auto &gamma = find(
      published,
      "inverse-compton-secondary-production_electron-positron_to_gamma_"
      "CMB_Dominguez2011_Nitu2021");
  const auto &lepton = find(
      published,
      "inverse-compton-secondary-production_electron-positron_to_"
      "electron-positron_CMB_Dominguez2011_Nitu2021");
  check(metadata(gamma.table, "quantity_id") ==
                "inverse_compton_secondary_production_rate" &&
            metadata(gamma.table, "projectile") == "electron_positron" &&
            metadata(gamma.table, "secondary") == "gamma" &&
            metadata(lepton.table, "secondary") == "electron_positron",
        "published inverse-Compton secondary identities are incomplete");

  for (const auto *secondary : {"gamma", "electron-positron"}) {
    const auto prefix = std::string(
        "inverse-compton-secondary-production_electron-positron_to_") +
                        secondary;
    const auto &cmb = find(published, prefix + "_CMB").table.fields()[0].values();
    const auto &ebl =
        find(published, prefix + "_Dominguez2011").table.fields()[0].values();
    const auto &radio =
        find(published, prefix + "_Nitu2021").table.fields()[0].values();
    const auto &full =
        find(published, prefix + "_CMB_Dominguez2011_Nitu2021")
            .table.fields()[0].values();
    for (std::size_t cell = 0; cell < full.size(); ++cell) {
      check(full[cell] == cmb[cell] + ebl[cell] + radio[cell],
            "published inverse-Compton secondary sum is not exact");
    }
  }
}

void test_sidecar_reports_the_grid() {
  const auto published = gnuprop::data::publish_tables(pair_master(), "pair.gpd");
  const auto &table =
      find(published,
           "proton-pair-production-loss_proton_CMB_Saldana2021");
  const auto text = gnuprop::data::describe_published_table(table, 4096);

  for (const auto *fragment :
       {"proton-pair-production-loss_proton_CMB_Saldana2021.gpd",
        "proton_energy [eV]", "2 nodes, logarithmic", "3 nodes, linear",
        "Logical columns", "proton_energy  redshift  value", "[s^-1]", "4096 bytes",
        "Saldana-Lopez et al. 2021 fiducial EBL (summed)", "radiation_field:"}) {
    check(text.find(fragment) != std::string::npos,
          std::string("the sidecar does not report ") + fragment);
  }
}

void test_sidecar_reports_zeros_below_threshold() {
  Table master(two_axes(),
               {Field("proton_beta_cmb", "s^-1", {0.0, 0.0, 1.0, 2.0, 3.0, 4.0})},
               {{"schema", "proton-pair-production-continuous-loss-v1"}});
  const auto published = gnuprop::data::publish_tables(master, "pair.gpd");
  const auto text =
      gnuprop::data::describe_published_table(published.front(), 128);
  check(text.find("2 exact zeros below threshold") != std::string::npos,
        "the sidecar must report how much of the table underflowed");
  check(text.find("smallest positive 1") != std::string::npos,
        "the sidecar must report the smallest positive value");
}

void test_index_lists_every_table() {
  const auto published = gnuprop::data::publish_tables(pair_master(), "pair.gpd");
  const std::vector<std::uintmax_t> byte_counts(published.size(), 512);
  const auto text =
      gnuprop::data::describe_published_directory(published, byte_counts);

  for (const auto &table : published) {
    check(text.find("`" + table.stem + ".gpd`") != std::string::npos,
          "the index does not list " + table.stem);
  }
  check(text.find("2 x 3") != std::string::npos,
        "the index must state each table's grid");
  check(text.find("never summed with each other") != std::string::npos,
        "the index must warn that the EBL models are alternatives");

  check_throws<std::invalid_argument>(
      [&published] {
        gnuprop::data::describe_published_directory(published, {1, 2});
      },
      "a byte count was accepted for only some of the tables");
}

void test_invalid_masters_are_rejected() {
  check_throws<std::invalid_argument>(
      [] {
        Table master(two_axes(),
                     {Field("proton_beta_cmb", "s^-1", {1, 2, 3, 4, 5, 6})},
                     {{"schema", "some-future-schema-v1"}});
        gnuprop::data::publish_tables(master, "x.gpd");
      },
      "a table with an unknown schema was packaged");

  check_throws<std::invalid_argument>(
      [] {
        Table master(two_axes(),
                     {Field("proton_beta_gilmore2012", "s^-1",
                            {1, 2, 3, 4, 5, 6})},
                     {{"schema", "proton-pair-production-continuous-loss-v1"}});
        gnuprop::data::publish_tables(master, "x.gpd");
      },
      "a table with an unknown photon field was packaged");

  check_throws<std::invalid_argument>(
      [] {
        // a photopion table whose generic 'ebl' component names no model
        Table master(
            {Axis("nucleon_energy", "eV", AxisScale::logarithmic,
                  {1.0e15, 1.0e20}),
             Axis("redshift", "1", AxisScale::linear, {0.0, 1.0, 2.0})},
            {Field("proton_beta_ebl", "s^-1", {1, 2, 3, 4, 5, 6})},
            {{"schema", "photopion-continuous-loss-v1"}});
        gnuprop::data::publish_tables(master, "x.gpd");
      },
      "an unlabelled EBL component was packaged");
}

} // namespace

void test_published_tables() {
  test_pair_production_split();
  test_sum_is_exact();
  test_metadata_is_pruned();
  test_photopion_uses_its_declared_model();
  test_radio_background_combinations();
  test_gamma_pair_production_is_published();
  test_inverse_compton_absorption_is_published();
  test_inverse_compton_secondaries_are_published();
  test_sidecar_reports_the_grid();
  test_sidecar_reports_zeros_below_threshold();
  test_index_lists_every_table();
  test_invalid_masters_are_rejected();
}
