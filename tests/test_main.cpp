#include <exception>
#include <iostream>

void test_table();
void test_binary_table();
void test_ebl_conversion();
void test_gamma_gamma();
void test_gamma_gamma_pair_production();
void test_inverse_compton_absorption();
void test_inverse_compton_secondaries();
void test_pair_production();
void test_photopion_secondaries();
void test_tabulated_photopion_kernel();
void test_physics();
void test_published_tables();
void test_radio_background();
void test_scalar_transport_table();

int main() {
  try {
    test_table();
    test_binary_table();
    test_ebl_conversion();
    test_gamma_gamma();
    test_gamma_gamma_pair_production();
    test_inverse_compton_absorption();
    test_inverse_compton_secondaries();
    test_pair_production();
    test_photopion_secondaries();
    test_tabulated_photopion_kernel();
    test_physics();
    test_published_tables();
    test_radio_background();
    test_scalar_transport_table();
    std::cout << "all tests passed\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "test failure: " << error.what() << '\n';
    return 1;
  }
}
