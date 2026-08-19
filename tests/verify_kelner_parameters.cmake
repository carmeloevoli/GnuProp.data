function(verify_parameter filename expected)
  set(path
    "${GNUPROP_SOURCE_DIR}/data/original/xsecs_kelner_2018/${filename}")
  if(NOT EXISTS "${path}")
    message(FATAL_ERROR "missing Kelner-Aharonian parameter table: ${path}")
  endif()
  file(SHA256 "${path}" actual)
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR
      "checksum mismatch for ${path}\nexpected: ${expected}\nactual:   ${actual}")
  endif()
endfunction()

verify_parameter(xsecs_KA2018_antiNuElectron.txt
  9d29009b6304dfb6fdc4f1653bacbe9e3e681afa90a331dba438e8635331f2d5)
verify_parameter(xsecs_KA2018_antiNuMu.txt
  4bd57ee957abb610d7203c8bb50a36e068138762cdbed00a1c3369c333d2f31e)
verify_parameter(xsecs_KA2018_electron.txt
  221ab1c10b9e23409b330b48340eaef767b7f328abcbfab15bcdb1c9ed99bc28)
verify_parameter(xsecs_KA2018_gamma.txt
  50a79400b7837facd38145332b8fdcea47d9ac4db6f14a71e881e07acdc5d9d2)
verify_parameter(xsecs_KA2018_nuElectron.txt
  ca34c98f840c151fb169042782c624fc7c3156255f154982795f7ec5d85f4731)
verify_parameter(xsecs_KA2018_nuMu.txt
  d6188b732c6bd80e3d4dcb6de09e80ab8c7de7b76f0c76d4bc42881a7eb11cd1)
verify_parameter(xsecs_KA2018_positron.txt
  1175f079bede09ad6ece95f7770f144de1eb3b391b7cbf342e0747ed8c7514b2)
