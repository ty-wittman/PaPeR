#pragma once
#include <vector>
#include "role_groups.h"
namespace pap_internal::search {
struct SearchInputs;
struct ConfigurationScore;
struct SideReduction;

void compute_diagnostics(
    const SearchInputs& input, const pap_internal::role_groups::RoleGroups& roles, int current_index,
    std::vector<ConfigurationScore>& configurations,
    const std::vector<SideReduction>* precomputed=nullptr,
    std::vector<SideReduction>* numerical_out=nullptr);


int choose_configuration(
    const SearchInputs& input, int current_index,
    const std::vector<ConfigurationScore>& configurations,
    bool& near_tie, int& rejection_reason);

int reconsider_current_parents(
    const SearchInputs& input, int current_index, int chosen_index,
    const std::vector<ConfigurationScore>& configurations,
    const std::vector<int>& newly_possible,
    std::vector<pap_internal::role_groups::Reconsidered>& compared);

}
