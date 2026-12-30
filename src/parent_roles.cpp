// Roles of the parents of a pedigree at rest: how a supplied pedigree is laid
// out for the search and which parents a result may call mother or father
//. The search uses the same groups while it moves.
#include <Rcpp.h>
#include <string>
#include "role_groups.h"
using namespace Rcpp;

// `parents`: one-based, 0 for none. `stated`: children whose two columns were
// given as mother and father; for the others the columns carry no role. A
// child whose parents would need one role twice is returned as `conflict`.
// `held`: stated roles nothing else settles count as known.
// [[Rcpp::export]]
List parent_roles_cpp(IntegerMatrix parents, LogicalVector stated, IntegerVector sex,
                      IntegerVector birth_lo, IntegerVector birth_hi, IntegerVector year_last,
                      NumericVector min_age, NumericVector max_age, bool held) {
  namespace role = pap_internal::role_groups;
  const int n = parents.nrow();
  if (parents.ncol() != 2 || stated.size() != n || sex.size() != n || birth_lo.size() != n ||
      birth_hi.size() != n || year_last.size() != n || min_age.size() != 2 || max_age.size() != 2)
    stop("parent role inputs differ in size");
  std::vector<int> recorded(1, 0);
  for (int value : sex) recorded.push_back(value == 1 || value == 2 ? value : 0);
  const auto possible = [&](int child, int parent, int side) {
    return role::years_allow(birth_lo[child - 1], birth_hi[child - 1], birth_lo[parent - 1],
      birth_hi[parent - 1], year_last[parent - 1], min_age[side - 1], max_age[side - 1]);
  };
  const bool by_sex = min_age[0] != min_age[1] || max_age[0] != max_age[1];
  const auto make = [&](const std::vector<int>& dams, const std::vector<int>& sires, std::vector<char> given) {
    return role::RoleGroups(recorded, dams, sires, by_sex ? role::RoleGroups::Possible(possible) : nullptr, std::move(given));
  };
  std::vector<int> dams(static_cast<std::size_t>(n + 1), 0), sires = dams;
  std::vector<char> supplied(static_cast<std::size_t>(n + 1), 0);
  if (held) for (int child = 1; child <= n; ++child) supplied[static_cast<std::size_t>(child)] = stated[child - 1] == TRUE;
  role::RoleGroups groups = make(dams, sires, supplied);
  List out;
  out["conflict"] = 0;
  for (int pass = 0; pass < 2; ++pass) for (int child = 1; child <= n; ++child) {
    if ((stated[child - 1] == TRUE) != (pass == 0)) continue;
    int dam = parents(child - 1, 0), sire = parents(child - 1, 1);
    if (dam < 0 || dam > n || sire < 0 || sire > n) stop("a parent index is out of range");
    if (!dam && !sire) continue;
    const auto fits = [&](int d, int s) {
      const auto swaps = groups.swaps(d, s);
      // Two statements cannot make one individual a mother and a father.
      return d != s && swaps.ready && (pass == 1 || swaps.groups.empty()) &&
        (!by_sex || ((!d || possible(child, d, 1)) && (!s || possible(child, s, 2))));
    };
    if (!fits(dam, sire)) {
      if (pass == 0 || !fits(sire, dam)) { out["conflict"] = child; return out; }
      std::swap(dam, sire);
    }
    for (int group : groups.swaps(dam, sire).groups) for (int c : groups.swap_group(group))
      std::swap(dams[static_cast<std::size_t>(c)], sires[static_cast<std::size_t>(c)]);
    dams[static_cast<std::size_t>(child)] = dam; sires[static_cast<std::size_t>(child)] = sire;
    groups.add(child, dam, sire);
  }
  if (held && groups.any()) {
    // Only a statement that nothing else settles stands as one, so a result of
    // the search is read as the search left it.
    const auto bare = make(dams, sires, {});
    for (int child = 1; child <= n; ++child) if (supplied[static_cast<std::size_t>(child)]) {
      supplied[static_cast<std::size_t>(child)] = 0;
      for (int p : {dams[static_cast<std::size_t>(child)], sires[static_cast<std::size_t>(child)]})
        if (bare.unsexed(p) && !bare.known(p)) supplied[static_cast<std::size_t>(child)] = 1;
    }
    groups = make(dams, sires, supplied);
  }
  IntegerMatrix arranged = clone(parents);
  for (int child = 1; child <= n; ++child) {
    arranged(child - 1, 0) = dams[static_cast<std::size_t>(child)];
    arranged(child - 1, 1) = sires[static_cast<std::size_t>(child)];
  }
  LogicalVector open(n), stands(n);
  for (int child = 1; child <= n; ++child) {
    stands[child - 1] = held && groups.any() && supplied[static_cast<std::size_t>(child)];
    for (int p : {dams[static_cast<std::size_t>(child)], sires[static_cast<std::size_t>(child)]})
      if (groups.unsexed(p) && !groups.known(p)) open[child - 1] = TRUE;
  }
  const auto rows = groups.table();
  const auto column = [&](int role::RoleGroups::Row::* field) {
    IntegerVector values(rows.size());
    for (std::size_t j = 0; j < rows.size(); ++j) values[j] = rows[j].*field;
    return values;
  };
  using Row = role::RoleGroups::Row;
  out["parents"] = arranged;
  out["open"] = open;            // children whose parents' roles are open
  out["supplied"] = stands;      // children whose stated roles rest on the statement alone
  out["table"] = DataFrame::create(_["parent"] = column(&Row::parent), _["role"] = column(&Row::role),
    _["basis"] = column(&Row::basis), _["mate"] = column(&Row::mate), _["child"] = column(&Row::child),
    _["through"] = column(&Row::through), _["mates"] = column(&Row::mates), _["linked"] = column(&Row::linked));
  return out;
}
