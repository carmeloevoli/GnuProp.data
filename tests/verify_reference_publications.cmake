function(verify_publication filename expected)
  set(path "${GNUPROP_SOURCE_DIR}/library/${filename}")
  if(NOT EXISTS "${path}")
    message(FATAL_ERROR "missing reference publication: ${path}")
  endif()
  file(SHA256 "${path}" actual)
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR
      "checksum mismatch for ${path}\nexpected: ${expected}\nactual:   ${actual}")
  endif()
endfunction()

verify_publication(
  Dominguez+11_1007.1459v4.pdf
  b1c28fc8dc44c10a9521cd55341b8ceea535b38805c9c025ac3f2c3485b3fd31
)
verify_publication(
  Saldana+21_2012.03035v2.pdf
  d1bd74a9e08980c52c13b0b9c920de3b3cc8ee1fc8a9f842547dffa20327834d
)
verify_publication(
  Agaronyan+83_Ap_19.pdf
  c01e9fcab9b36fa3c19ee8d5ea4fae8c99213f93abc3d254ed9c907e1dab90b2
)
verify_publication(
  Chodorowski+92_ApJ_400.pdf
  82a7292299f6702a8cd58a7a6e0079dced0e0671b7e05b562be3686c2cd8899d
)
verify_publication(
  Kelner+08_0803.0688v3.pdf
  f8f89dd8e3cd5d2ec1c432038027117f03b1b12c0ff5524255568e3719fdbe6a
)
verify_publication(
  Mücke+00_9903478v1.pdf
  6a74b710a8aea7428101dd796fc8c6741ef19b5b8aac09fca4f4dae191966c6d
)
verify_publication(
  Nitu+20_2004.13596v1.pdf
  66c3d7815b3f86d0929f53bf8f9026a3d361b3d658fee34d5fd90223f8660447
)
