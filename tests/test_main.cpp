#include <exception>
#include <iostream>

void test_table();
void test_binary_table();
void test_ebl_conversion();
void test_gamma_gamma();
void test_pair_production();
void test_photopion_secondaries();
void test_tabulated_photopion_kernel();
void test_physics();

int main() {
  try {
    test_table();
    test_binary_table();
    test_ebl_conversion();
    test_gamma_gamma();
    test_pair_production();
    test_photopion_secondaries();
    test_tabulated_photopion_kernel();
    test_physics();
    std::cout << "all tests passed\n";
    return 0;
  } catch (const std::exception &error) {
    std::cerr << "test failure: " << error.what() << '\n';
    return 1;
  }
}
