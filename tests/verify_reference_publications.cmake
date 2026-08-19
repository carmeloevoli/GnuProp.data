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
  Chodorowski+92_ApJ_400.pdf
  82a7292299f6702a8cd58a7a6e0079dced0e0671b7e05b562be3686c2cd8899d
)
verify_publication(
  Kelner+08_PRD_78.pdf
  93d0bd1eddf62244204adb1f9b30ba24d21c05f6b09e1614243cbf7e25bf7c81
)
