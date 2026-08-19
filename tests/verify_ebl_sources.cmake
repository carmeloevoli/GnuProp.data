function(verify_source model filename expected)
  set(path "${GNUPROP_SOURCE_DIR}/data/original/${model}/${filename}")
  if(NOT EXISTS "${path}")
    message(FATAL_ERROR "missing archived EBL source: ${path}")
  endif()
  file(SHA256 "${path}" actual)
  if(NOT actual STREQUAL expected)
    message(FATAL_ERROR
      "checksum mismatch for ${path}\nexpected: ${expected}\nactual:   ${actual}")
  endif()
endfunction()

verify_source(
  ebl_dominguez_2011 ebl_dominguez2011_fiducial.txt
  376fc451e1c5e934c373b063c4b3b55251143db8718f64e5b0bd751ba4810a5e
)
verify_source(
  ebl_dominguez_2011 ebl_dominguez2011_lower.txt
  f3394b495f0c3ea35df19fcc6e5234a4b5c6b0d1299604e6ece8aac88c2bae3e
)
verify_source(
  ebl_dominguez_2011 ebl_dominguez2011_upper.txt
  4c4ce826b6e5bf60228bef1b137f25d061b628a0f837498d3a6628d419a11d8d
)
verify_source(
  ebl_dominguez_2011 tau_dominguez2011_fiducial.txt
  7acdd7e47bf1536cf0ea646a2dc4cf354b796511db27fa2d9811dbfd767e79d4
)
verify_source(
  ebl_dominguez_2011 tau_dominguez2011_lower.txt
  a452b3fdd3a762fa7f890b644f42584439148a64e0097962930756c8df8627ca
)
verify_source(
  ebl_dominguez_2011 tau_dominguez2011_upper.txt
  79d07d6cf0ca81e79cbb8b9b596a880d2de94203cd35f9d30a3631dd09973298
)
verify_source(
  ebl_saldana_2021 ebl_saldana2021_fiducial.txt
  c390d424f9f28817bb5f3ce3817165d0a676e1c5c0dbeb0d5113a0dbd11f4dd1
)
verify_source(
  ebl_saldana_2021 ebl_saldana2021_uncertainties.txt
  5318e9448b822774d4e3ed7f5486d8f4867b1b9ba0ca22303bb4b31e470b3a1c
)
verify_source(
  ebl_saldana_2021 tau_saldana2021_fiducial.txt
  db465aa558db33fa0ab0390a8e3ed3ec4a3ab3192ab0311e178dacbe5b96dad9
)
verify_source(
  ebl_saldana_2021 tau_saldana2021_lower.txt
  ce1d3ceb11ca65b334820ffc3fb284b641ff7ec6bb65b3951868bcebaa1dc04f
)
verify_source(
  ebl_saldana_2021 tau_saldana2021_upper.txt
  6d7d6982beba557a307d4e40f0206df3c252218815f408d12bd517b9b62cb660
)
