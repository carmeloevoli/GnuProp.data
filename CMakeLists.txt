cmake_minimum_required(VERSION 3.16)

project(
  GnuPropData
  VERSION 0.1.0
  DESCRIPTION "Reproducible interaction tables for high-energy particle propagation"
  LANGUAGES CXX
)

include(CTest)
include(CMakePackageConfigHelpers)
include(GNUInstallDirs)

option(GNUPROP_BUILD_TOOLS "Build GnuProp.data command-line tools" ON)
option(GNUPROP_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)

add_library(gnuprop_data
  src/aharonian_1983_gamma_gamma_pair_production.cpp
  src/binary_table.cpp
  src/breit_wheeler.cpp
  src/chodorowski_1992_pair_production.cpp
  src/cmb_photon_field.cpp
  src/cosmology.cpp
  src/dominguez_2011_ebl.cpp
  src/ebl_conversion.cpp
  src/gamma_gamma_optical_depth.cpp
  src/gamma_gamma_optical_depth_table.cpp
  src/gamma_gamma_optical_depth_table_reader.cpp
  src/gamma_gamma_pair_production.cpp
  src/gamma_gamma_pair_production_table.cpp
  src/gamma_gamma_pair_production_table_reader.cpp
  src/inverse_compton_absorption.cpp
  src/inverse_compton_absorption_table.cpp
  src/inverse_compton_secondary_production.cpp
  src/inverse_compton_secondary_production_table.cpp
  src/jones_1968_inverse_compton.cpp
  src/photopion_continuous_losses.cpp
  src/photopion_loss_table.cpp
  src/photopion_kernel_conversion.cpp
  src/photopion_secondary_model.cpp
  src/kelner_aharonian_2008_photopion.cpp
  src/klein_nishina.cpp
  src/nitu_2021_radio_photon_field.cpp
  src/photopion_secondary_production.cpp
  src/photopion_secondary_production_table.cpp
  src/photopion_secondary_production_table_reader.cpp
  src/photopion_table.cpp
  src/published_tables.cpp
  src/proton_pair_production_losses.cpp
  src/proton_pair_production_loss_table.cpp
  src/proton_pair_production_table.cpp
  src/sophia_photopion.cpp
  src/sophia_tabulated_inelasticity.cpp
  src/saldana_2021_ebl.cpp
  src/scalar_transport_table.cpp
  src/table.cpp
  src/tabulated_photon_field.cpp
  src/tabulated_photopion_secondary_model.cpp
  src/text_input.cpp
)
add_library(GnuProp::data ALIAS gnuprop_data)
set_target_properties(gnuprop_data PROPERTIES EXPORT_NAME data)

target_compile_features(gnuprop_data PUBLIC cxx_std_17)
target_include_directories(gnuprop_data
  PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

if(CMAKE_CXX_COMPILER_ID MATCHES "Clang|GNU")
  target_compile_options(gnuprop_data PRIVATE -Wall -Wextra -Wpedantic)
  if(GNUPROP_WARNINGS_AS_ERRORS)
    target_compile_options(gnuprop_data PRIVATE -Werror)
  endif()
elseif(MSVC)
  target_compile_options(gnuprop_data PRIVATE /W4)
  if(GNUPROP_WARNINGS_AS_ERRORS)
    target_compile_options(gnuprop_data PRIVATE /WX)
  endif()
endif()

if(GNUPROP_BUILD_TOOLS)
  add_executable(gnuprop-table-info apps/gnuprop-table-info.cpp)
  target_link_libraries(gnuprop-table-info PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-photopion apps/gnuprop-generate-photopion.cpp)
  target_link_libraries(gnuprop-generate-photopion PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-photopion-secondaries
    apps/gnuprop-generate-photopion-secondaries.cpp)
  target_link_libraries(gnuprop-generate-photopion-secondaries
    PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-optical-depth
    apps/gnuprop-generate-optical-depth.cpp)
  target_link_libraries(gnuprop-generate-optical-depth PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-gamma-gamma-pairs
    apps/gnuprop-generate-gamma-gamma-pairs.cpp)
  target_link_libraries(gnuprop-generate-gamma-gamma-pairs
    PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-pair-production
    apps/gnuprop-generate-pair-production.cpp)
  target_link_libraries(gnuprop-generate-pair-production PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-pair-absorption
    apps/gnuprop-generate-pair-absorption.cpp)
  target_link_libraries(gnuprop-generate-pair-absorption PRIVATE GnuProp::data)
  add_executable(gnuprop-generate-inverse-compton-secondaries
    apps/gnuprop-generate-inverse-compton-secondaries.cpp)
  target_link_libraries(gnuprop-generate-inverse-compton-secondaries
    PRIVATE GnuProp::data)
  add_executable(gnuprop-convert-dominguez2011
    apps/gnuprop-convert-dominguez2011.cpp)
  target_link_libraries(gnuprop-convert-dominguez2011 PRIVATE GnuProp::data)
  add_executable(gnuprop-convert-saldana2021
    apps/gnuprop-convert-saldana2021.cpp)
  target_link_libraries(gnuprop-convert-saldana2021 PRIVATE GnuProp::data)
  add_executable(gnuprop-convert-kelner2008
    apps/gnuprop-convert-kelner2008.cpp)
  target_link_libraries(gnuprop-convert-kelner2008 PRIVATE GnuProp::data)
  add_executable(gnuprop-publish-tables apps/gnuprop-publish-tables.cpp)
  target_link_libraries(gnuprop-publish-tables PRIVATE GnuProp::data)
  install(TARGETS gnuprop-table-info gnuprop-generate-photopion
                  gnuprop-generate-photopion-secondaries
                  gnuprop-generate-optical-depth
                  gnuprop-generate-gamma-gamma-pairs
                  gnuprop-generate-pair-production
                  gnuprop-generate-pair-absorption
                  gnuprop-generate-inverse-compton-secondaries
                  gnuprop-convert-dominguez2011 gnuprop-convert-saldana2021
                  gnuprop-convert-kelner2008 gnuprop-publish-tables
          RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})

  # The official table set.  Every generator runs at its production settings
  # into a staging directory, then gnuprop-publish-tables splits the components
  # into one scalar file per physical identity and radiation field. Not part of ALL: it
  # takes a few minutes and writes outside the build tree.
  set(GNUPROP_PRODUCTION_DIR "${CMAKE_SOURCE_DIR}/output"
      CACHE PATH "where the official .gpd tables are published")
  set(GNUPROP_MASTER_DIR "${CMAKE_CURRENT_BINARY_DIR}/production-masters")
  # the redshift grid shared by the two photopion tables, so their CMB
  # component is one file rather than two that disagree on their nodes
  set(GNUPROP_PHOTOPION_Z_ARGS --redshift-max 3.9 --redshift-nodes 79)

  add_custom_target(production-tables
    COMMAND ${CMAKE_COMMAND} -E make_directory "${GNUPROP_MASTER_DIR}"
    COMMAND $<TARGET_FILE:gnuprop-generate-photopion>
            --data-dir data
            --ebl dominguez2011 ${GNUPROP_PHOTOPION_Z_ARGS}
            --output "${GNUPROP_MASTER_DIR}/photopion-dominguez2011.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-photopion>
            --data-dir data
            --ebl saldana2021 ${GNUPROP_PHOTOPION_Z_ARGS}
            --output "${GNUPROP_MASTER_DIR}/photopion-saldana2021.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-pair-production>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/pair-production.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-optical-depth>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/optical-depth.gpd"
            --absorption-output "${GNUPROP_MASTER_DIR}/absorption-rate.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-gamma-gamma-pairs>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/gamma-gamma-pairs.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-pair-absorption>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/pair-absorption.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-inverse-compton-secondaries>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/inverse-compton-secondaries.gpd"
    COMMAND $<TARGET_FILE:gnuprop-generate-photopion-secondaries>
            --data-dir data
            --output "${GNUPROP_MASTER_DIR}/secondaries.gpd"
    COMMAND $<TARGET_FILE:gnuprop-publish-tables>
            --output-dir "${GNUPROP_PRODUCTION_DIR}"
            --input "${GNUPROP_MASTER_DIR}/photopion-dominguez2011.gpd"
            --input "${GNUPROP_MASTER_DIR}/photopion-saldana2021.gpd"
            --input "${GNUPROP_MASTER_DIR}/pair-production.gpd"
            --input "${GNUPROP_MASTER_DIR}/optical-depth.gpd"
            --input "${GNUPROP_MASTER_DIR}/absorption-rate.gpd"
            --input "${GNUPROP_MASTER_DIR}/gamma-gamma-pairs.gpd"
            --input "${GNUPROP_MASTER_DIR}/pair-absorption.gpd"
            --input "${GNUPROP_MASTER_DIR}/inverse-compton-secondaries.gpd"
            --input "${GNUPROP_MASTER_DIR}/secondaries.gpd"
    DEPENDS gnuprop-generate-photopion gnuprop-generate-pair-production
            gnuprop-generate-optical-depth
            gnuprop-generate-gamma-gamma-pairs
            gnuprop-generate-pair-absorption
            gnuprop-generate-inverse-compton-secondaries
            gnuprop-generate-photopion-secondaries gnuprop-publish-tables
    WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
    COMMENT "Generating and publishing the official tables"
    VERBATIM)
endif()

if(BUILD_TESTING)
  add_executable(gnuprop_data_tests
    tests/test_binary_table.cpp
    tests/test_ebl_conversion.cpp
    tests/test_gamma_gamma.cpp
    tests/test_gamma_gamma_pair_production.cpp
    tests/test_inverse_compton_absorption.cpp
    tests/test_inverse_compton_secondaries.cpp
    tests/test_main.cpp
    tests/test_pair_production.cpp
    tests/test_photopion_secondaries.cpp
    tests/test_physics.cpp
    tests/test_published_tables.cpp
    tests/test_radio_background.cpp
    tests/test_scalar_transport_table.cpp
    tests/test_table.cpp
  )
  target_link_libraries(gnuprop_data_tests PRIVATE GnuProp::data)
  target_compile_definitions(gnuprop_data_tests PRIVATE
    GNUPROP_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/data"
    GNUPROP_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}"
    GNUPROP_TEST_BINARY_DIR="${CMAKE_CURRENT_BINARY_DIR}"
  )
  add_test(NAME gnuprop_data_tests COMMAND gnuprop_data_tests)
  add_test(NAME gnuprop_verify_ebl_sources
    COMMAND ${CMAKE_COMMAND}
      -DGNUPROP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_ebl_sources.cmake
  )
  add_test(NAME gnuprop_verify_reference_publications
    COMMAND ${CMAKE_COMMAND}
      -DGNUPROP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_reference_publications.cmake
  )
  add_test(NAME gnuprop_verify_kelner_parameters
    COMMAND ${CMAKE_COMMAND}
      -DGNUPROP_SOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
      -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_kelner_parameters.cmake
  )
  if(GNUPROP_BUILD_TOOLS)
    add_test(NAME gnuprop_generate_photopion_smoke
      COMMAND gnuprop-generate-photopion
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e19
        --energy-max 1e20
        --energy-nodes 3
        --output ${CMAKE_CURRENT_BINARY_DIR}/photopion-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_photopion_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/photopion-smoke.gpd
    )
    add_test(NAME gnuprop_generate_photopion_secondaries_smoke
      COMMAND gnuprop-generate-photopion-secondaries
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e19
        --energy-max 1e20
        --energy-nodes 2
        --x-min 1e-5
        --x-max 1e-3
        --x-nodes 2
        --redshift-max 0.1
        --redshift-nodes 2
        --output ${CMAKE_CURRENT_BINARY_DIR}/photopion-secondaries-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_photopion_secondaries_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/photopion-secondaries-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_photopion_secondaries_smoke PROPERTIES
      DEPENDS gnuprop_generate_photopion_secondaries_smoke
      PASS_REGULAR_EXPRESSION
        "schema: photopion-secondary-production-rate-v1"
    )
    set_tests_properties(gnuprop_inspect_photopion_smoke PROPERTIES
      DEPENDS gnuprop_generate_photopion_smoke
      PASS_REGULAR_EXPRESSION "schema: photopion-continuous-loss-v1"
    )
    add_test(NAME gnuprop_convert_saldana2021_smoke
      COMMAND gnuprop-convert-saldana2021
        --source-dir ${CMAKE_CURRENT_SOURCE_DIR}/data/original/ebl_saldana_2021
        --output ${CMAKE_CURRENT_BINARY_DIR}/ebl-saldana2021-fiducial.txt
    )
    add_test(NAME gnuprop_convert_dominguez2011_smoke
      COMMAND gnuprop-convert-dominguez2011
        --source-dir ${CMAKE_CURRENT_SOURCE_DIR}/data/original/ebl_dominguez_2011
        --output ${CMAKE_CURRENT_BINARY_DIR}/ebl-dominguez2011-fiducial.txt
    )
    add_test(NAME gnuprop_verify_consumer_package
      COMMAND ${CMAKE_COMMAND}
        -DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}
        -DBUILD_DIR=${CMAKE_CURRENT_BINARY_DIR}
        -DSCRATCH_DIR=${CMAKE_CURRENT_BINARY_DIR}/consumer-package
        -DBUILD_CONFIG=$<IF:$<BOOL:${CMAKE_BUILD_TYPE}>,${CMAKE_BUILD_TYPE},Release>
        -P ${CMAKE_CURRENT_SOURCE_DIR}/tests/verify_consumer_package.cmake
    )
    add_test(NAME gnuprop_convert_kelner2008_smoke
      COMMAND gnuprop-convert-kelner2008
        --source-dir ${CMAKE_CURRENT_SOURCE_DIR}/data/original/xsecs_kelner_2018
        --eta-nodes 20
        --x-nodes 20
        --output ${CMAKE_CURRENT_BINARY_DIR}/photopion-kernels-kelner2008.txt
    )
    add_test(NAME gnuprop_generate_optical_depth_smoke
      COMMAND gnuprop-generate-optical-depth
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e11
        --energy-max 1e15
        --energy-nodes 3
        --redshift-max 0.1
        --redshift-nodes 3
        --output ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-optical-depth-smoke.gpd
        --absorption-output ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-absorption-rate-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_optical_depth_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-optical-depth-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_optical_depth_smoke PROPERTIES
      DEPENDS gnuprop_generate_optical_depth_smoke
      PASS_REGULAR_EXPRESSION "schema: gamma-gamma-optical-depth-v2"
    )
    add_test(NAME gnuprop_inspect_absorption_rate_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-absorption-rate-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_absorption_rate_smoke PROPERTIES
      DEPENDS gnuprop_generate_optical_depth_smoke
      PASS_REGULAR_EXPRESSION "schema: gamma-gamma-absorption-rate-v1"
    )
    add_test(NAME gnuprop_generate_gamma_gamma_pairs_smoke
      COMMAND gnuprop-generate-gamma-gamma-pairs
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e14
        --energy-max 1e15
        --energy-nodes 2
        --x-min 1e-5
        --x-max 0.5
        --x-nodes 3
        --redshift-max 0.1
        --redshift-nodes 2
        --output ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-pairs-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_gamma_gamma_pairs_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-pairs-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_gamma_gamma_pairs_smoke PROPERTIES
      DEPENDS gnuprop_generate_gamma_gamma_pairs_smoke
      PASS_REGULAR_EXPRESSION "schema: gamma-gamma-pair-production-rate-v1"
    )
    add_test(NAME gnuprop_generate_pair_absorption_smoke
      COMMAND gnuprop-generate-pair-absorption
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e9
        --energy-max 1e12
        --energy-nodes 2
        --redshift-max 0.1
        --redshift-nodes 2
        --output ${CMAKE_CURRENT_BINARY_DIR}/pair-absorption-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_pair_absorption_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/pair-absorption-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_pair_absorption_smoke PROPERTIES
      DEPENDS gnuprop_generate_pair_absorption_smoke
      PASS_REGULAR_EXPRESSION "schema: inverse-compton-absorption-rate-v1"
    )
    add_test(NAME gnuprop_generate_inverse_compton_secondaries_smoke
      COMMAND gnuprop-generate-inverse-compton-secondaries
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e9
        --energy-max 1e12
        --energy-nodes 2
        --transfer-min 1e-12
        --retained-min 1e-3
        --transfer-nodes 3
        --redshift-max 0.1
        --redshift-nodes 2
        --output ${CMAKE_CURRENT_BINARY_DIR}/inverse-compton-secondaries-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_inverse_compton_secondaries_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/inverse-compton-secondaries-smoke.gpd
    )
    set_tests_properties(
      gnuprop_inspect_inverse_compton_secondaries_smoke PROPERTIES
      DEPENDS gnuprop_generate_inverse_compton_secondaries_smoke
      PASS_REGULAR_EXPRESSION
        "schema: inverse-compton-secondary-production-rate-v1"
    )
    add_test(NAME gnuprop_generate_pair_production_smoke
      COMMAND gnuprop-generate-pair-production
        --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
        --energy-min 1e17
        --energy-max 1e20
        --energy-nodes 3
        --redshift-max 0.1
        --redshift-nodes 3
        --output ${CMAKE_CURRENT_BINARY_DIR}/pair-production-smoke.gpd
    )
    add_test(NAME gnuprop_inspect_pair_production_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/pair-production-smoke.gpd
    )
    set_tests_properties(gnuprop_inspect_pair_production_smoke PROPERTIES
      DEPENDS gnuprop_generate_pair_production_smoke
      PASS_REGULAR_EXPRESSION
        "schema: proton-pair-production-continuous-loss-v1"
    )
    # the whole publishing path, on the tables the smoke tests just generated:
    # two photopion masters that agree on their CMB component, and a
    # pair-production master whose sums have to be computed
    foreach(model dominguez2011 saldana2021)
      add_test(NAME gnuprop_generate_photopion_${model}_smoke
        COMMAND gnuprop-generate-photopion
          --data-dir ${CMAKE_CURRENT_SOURCE_DIR}/data
          --ebl ${model}
          --energy-min 1e19
          --energy-max 1e20
          --energy-nodes 3
          --redshift-max 0.1
          --redshift-nodes 3
          --output ${CMAKE_CURRENT_BINARY_DIR}/photopion-${model}-smoke.gpd
      )
    endforeach()
    add_test(NAME gnuprop_publish_tables_smoke
      COMMAND gnuprop-publish-tables
        --output-dir ${CMAKE_CURRENT_BINARY_DIR}/published-smoke
        --input ${CMAKE_CURRENT_BINARY_DIR}/photopion-dominguez2011-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/photopion-saldana2021-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/pair-production-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-optical-depth-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-absorption-rate-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/gamma-gamma-pairs-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/pair-absorption-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/inverse-compton-secondaries-smoke.gpd
        --input ${CMAKE_CURRENT_BINARY_DIR}/photopion-secondaries-smoke.gpd
    )
    set_tests_properties(gnuprop_publish_tables_smoke PROPERTIES
      DEPENDS "gnuprop_generate_photopion_dominguez2011_smoke;\
gnuprop_generate_photopion_saldana2021_smoke;\
gnuprop_generate_pair_production_smoke;\
gnuprop_generate_optical_depth_smoke;\
gnuprop_generate_gamma_gamma_pairs_smoke;\
gnuprop_generate_pair_absorption_smoke;\
gnuprop_generate_inverse_compton_secondaries_smoke;\
gnuprop_generate_photopion_secondaries_smoke"
      PASS_REGULAR_EXPRESSION "published 79 tables to"
    )
    add_test(NAME gnuprop_inspect_published_smoke
      COMMAND gnuprop-table-info
        ${CMAKE_CURRENT_BINARY_DIR}/published-smoke/proton-pair-production-loss_proton_CMB_Dominguez2011.gpd
    )
    set_tests_properties(gnuprop_inspect_published_smoke PROPERTIES
      DEPENDS gnuprop_publish_tables_smoke
      PASS_REGULAR_EXPRESSION "radiation_field: CMB_Dominguez2011"
    )
  endif()
endif()

install(TARGETS gnuprop_data
  EXPORT GnuPropDataTargets
  ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
  LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
  RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES
  data/ebl_Dominguez2011_fiducial.txt
  data/ebl_Saldana2021_fiducial.txt
  data/inelasticity_photopion_sophia.txt
  data/kernels_photopion_kelner2008.txt
  data/xsecs_photopion_sophia.txt
  DESTINATION ${CMAKE_INSTALL_DATADIR}/GnuPropData
)
install(DIRECTORY data/original/
  DESTINATION ${CMAKE_INSTALL_DATADIR}/GnuPropData/original
)
install(EXPORT GnuPropDataTargets
  FILE GnuPropDataTargets.cmake
  NAMESPACE GnuProp::
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GnuPropData
)
configure_package_config_file(
  cmake/GnuPropDataConfig.cmake.in
  ${CMAKE_CURRENT_BINARY_DIR}/GnuPropDataConfig.cmake
  INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GnuPropData
)
write_basic_package_version_file(
  ${CMAKE_CURRENT_BINARY_DIR}/GnuPropDataConfigVersion.cmake
  VERSION ${PROJECT_VERSION}
  COMPATIBILITY SameMajorVersion
)
install(FILES
  ${CMAKE_CURRENT_BINARY_DIR}/GnuPropDataConfig.cmake
  ${CMAKE_CURRENT_BINARY_DIR}/GnuPropDataConfigVersion.cmake
  DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GnuPropData
)
