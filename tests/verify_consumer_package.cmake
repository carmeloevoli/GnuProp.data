# Installs the project into a scratch prefix and checks that what lands there is
# enough for an external C++17 code. Two things are verified that a build-tree
# test cannot see:
#
#   1. every generator runs against the installed data directory alone, which
#      catches a canonical input that was built but never added to install();
#   2. a standalone project finds the package with find_package(GnuPropData),
#      compiles against the installed headers, links GnuProp::data, and reads
#      the tables back.

function(run description)
  execute_process(COMMAND ${ARGN} RESULT_VARIABLE status OUTPUT_VARIABLE out
                  ERROR_VARIABLE err)
  if(NOT status EQUAL 0)
    message(FATAL_ERROR "${description} failed (${status})\n${out}\n${err}")
  endif()
endfunction()

set(prefix "${SCRATCH_DIR}/prefix")
set(tables "${SCRATCH_DIR}/tables")
set(consumer_build "${SCRATCH_DIR}/consumer-build")
file(REMOVE_RECURSE "${prefix}" "${tables}" "${consumer_build}")
file(MAKE_DIRECTORY "${tables}")

run("install" ${CMAKE_COMMAND} --install "${BUILD_DIR}" --prefix "${prefix}")

set(data "${prefix}/share/GnuPropData")
foreach(required
    xsecs_photopion_sophia.txt
    inelasticity_photopion_sophia.txt
    kernels_photopion_kelner2008.txt
    ebl_Dominguez2011_fiducial.txt
    ebl_Saldana2021_fiducial.txt)
  if(NOT EXISTS "${data}/${required}")
    message(FATAL_ERROR "canonical input '${required}' was not installed")
  endif()
endforeach()

# Tiny grids: this is about the installed inputs being complete, not physics.
# The photopion generator has no redshift options: it uses the EBL model's
# own redshift grid.
run("photopion generator" "${prefix}/bin/gnuprop-generate-photopion"
    --data-dir "${data}" --energy-min 1e19 --energy-max 1e20 --energy-nodes 2
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/photopion.gpd")
run("pair-production generator" "${prefix}/bin/gnuprop-generate-pair-production"
    --data-dir "${data}" --energy-min 1e19 --energy-max 1e20 --energy-nodes 2
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/pair-production.gpd")
run("optical-depth generator" "${prefix}/bin/gnuprop-generate-optical-depth"
    --data-dir "${data}" --energy-min 1e11 --energy-max 1e15 --energy-nodes 3
    --redshift-max 0.1 --redshift-nodes 3
    --output "${tables}/optical-depth.gpd"
    --absorption-output "${tables}/absorption-rate.gpd")
run("secondaries generator" "${prefix}/bin/gnuprop-generate-photopion-secondaries"
    --data-dir "${data}" --energy-min 1e19 --energy-max 1e20 --energy-nodes 2
    --x-min 1e-4 --x-max 1e-2 --x-nodes 3
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/secondaries.gpd")
run("gamma-gamma pair generator" "${prefix}/bin/gnuprop-generate-gamma-gamma-pairs"
    --data-dir "${data}" --energy-min 1e14 --energy-max 1e15 --energy-nodes 2
    --x-min 1e-4 --x-max 0.5 --x-nodes 3
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/gamma-gamma-pairs.gpd")
run("pair-absorption generator" "${prefix}/bin/gnuprop-generate-pair-absorption"
    --data-dir "${data}" --energy-min 1e9 --energy-max 1e12 --energy-nodes 2
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/pair-absorption.gpd")
run("inverse-Compton secondary generator"
    "${prefix}/bin/gnuprop-generate-inverse-compton-secondaries"
    --data-dir "${data}" --energy-min 1e9 --energy-max 1e12 --energy-nodes 2
    --transfer-min 1e-12 --retained-min 1e-3 --transfer-nodes 3
    --redshift-max 0.1 --redshift-nodes 2
    --output "${tables}/inverse-compton-secondaries.gpd")
run("table publisher" "${prefix}/bin/gnuprop-publish-tables"
    --output-dir "${tables}/published"
    --input "${tables}/photopion.gpd"
    --input "${tables}/pair-production.gpd"
    --input "${tables}/optical-depth.gpd"
    --input "${tables}/absorption-rate.gpd"
    --input "${tables}/gamma-gamma-pairs.gpd"
    --input "${tables}/pair-absorption.gpd"
    --input "${tables}/inverse-compton-secondaries.gpd"
    --input "${tables}/secondaries.gpd")

run("consumer configure" ${CMAKE_COMMAND} -S "${SOURCE_DIR}/tests/consumer"
    -B "${consumer_build}" -DCMAKE_PREFIX_PATH=${prefix}
    -DCMAKE_BUILD_TYPE=${BUILD_CONFIG})
run("consumer build" ${CMAKE_COMMAND} --build "${consumer_build}")

find_program(consumer gnuprop_consumer PATHS "${consumer_build}" NO_DEFAULT_PATH)
if(NOT consumer)
  message(FATAL_ERROR "the consumer executable was not produced")
endif()
set(published "${tables}/published")
run("consumer run" "${consumer}"
    "${published}/photopion-continuous-loss_proton_CMB_Dominguez2011.gpd"
    "${published}/proton-pair-production-loss_proton_CMB_Dominguez2011.gpd"
    "${published}/photopion-secondary-production_proton_to_gamma_CMB_Dominguez2011.gpd"
    "${published}/gamma-gamma-pair-production_gamma_to_electron-positron_CMB_Dominguez2011_Nitu2021.gpd"
    "${published}/gamma-gamma-optical-depth_gamma_CMB_Dominguez2011_Nitu2021.gpd"
    "${published}/gamma-gamma-absorption-rate_gamma_CMB_Dominguez2011_Nitu2021.gpd"
    "${published}/inverse-compton-absorption-rate_electron-positron_CMB_Dominguez2011_Nitu2021.gpd"
    "${published}/inverse-compton-secondary-production_electron-positron_to_gamma_CMB_Dominguez2011_Nitu2021.gpd"
    "${published}/inverse-compton-secondary-production_electron-positron_to_electron-positron_CMB_Dominguez2011_Nitu2021.gpd")
