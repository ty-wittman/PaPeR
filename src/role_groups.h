#ifndef PAP_ROLE_GROUPS_H
#define PAP_ROLE_GROUPS_H
// Which genotyped parent is the mother and which the father, worked out from
// the current pedigree and never stored as a fact.
//
// Two parents of unrecorded sex are linked when they share a child: one is its
// mother and the other its father. Linked parents form a role group. Within a
// group every role is fixed up to one swap of the whole group. A group is known
// when a member shares a child with a parent of recorded sex, or when hard age
// limits leave one of its two arrangements; otherwise its roles are open.
//
// The pedigree is stored in two columns. For a known role the column is the
// role. For an open group it is a storage position only: consistent within the
// group, otherwise arbitrary, and swapped for the whole group when needed.
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace pap_internal::role_groups {

enum Basis : int { basis_open = 0, basis_mate = 1, basis_age = 2, basis_supplied = 3 };

class RoleGroups {
 public:
  // Whether recorded birth years and hard age limits allow `parent` to be the
  // child's mother (side 1) or father (side 2). Needed only when the limits
  // differ between the sexes.
  using Possible = std::function<bool(int child, int parent, int side)>;

  RoleGroups() = default;
  // One-based vectors; sex is 1 female, 2 male, anything else unrecorded.
  // `supplied` marks children whose two columns were given as roles.
  RoleGroups(std::vector<int> sex, const std::vector<int>& dam,
             const std::vector<int>& sire, Possible possible = {},
             std::vector<char> supplied = {})
      : sex_(std::move(sex)), possible_(std::move(possible)),
        supplied_(std::move(supplied)) {
    const std::size_t n = sex_.size();
    for (std::size_t v = 1; v < n; ++v) {
      if (sex_[v] != 1 && sex_[v] != 2) { sex_[v] = 0; any_ = true; }
    }
    if (!any_) return;
    dam_.assign(n, 0); sire_.assign(n, 0);
    births_.resize(n); group_.assign(n, 0); column_.assign(n, 0); mark_.assign(n, 0);
    groups_.resize(1);
    for (std::size_t c = 1; c < n; ++c) {
      for (int side = 1; side <= 2; ++side) {
        const int p = side == 1 ? dam[c] : sire[c];
        if (!unsexed(p)) continue;
        if (column_[p] && column_[p] != side) { valid_ = false; return; }
        column_[p] = side;
      }
    }
    std::fill(column_.begin(), column_.end(), 0);
    for (std::size_t c = 1; c < n; ++c) add(static_cast<int>(c), dam[c], sire[c]);
  }

  bool any() const { return any_; }        // some individual has no recorded sex
  bool valid() const { return valid_; }    // no unsexed individual sits in both columns
  bool unsexed(int v) const { return any_ && v > 0 && sex_[static_cast<std::size_t>(v)] == 0; }
  int recorded(int v) const { return v > 0 ? sex_[static_cast<std::size_t>(v)] : 0; }
  int group(int v) const { return unsexed(v) ? group_[static_cast<std::size_t>(v)] : 0; }
  // Recorded sex, or the storage column of an unsexed parent; 0 for an unsexed
  // individual with no child.
  int column(int v) const {
    if (v <= 0) return 0;
    return unsexed(v) ? column_[static_cast<std::size_t>(v)] : recorded(v);
  }
  bool known_group(int g) const { return g > 0 && groups_[static_cast<std::size_t>(g)].known(); }
  // The role is settled: the column is the sex.
  bool known(int v) const { return v > 0 && (!unsexed(v) || known_group(group(v))); }
  bool supplied(int child) const {
    return static_cast<std::size_t>(child) < supplied_.size() && supplied_[static_cast<std::size_t>(child)];
  }
  int dam(int child) const { return dam_[static_cast<std::size_t>(child)]; }
  int sire(int child) const { return sire_[static_cast<std::size_t>(child)]; }
  const std::vector<int>& members(int g) const { return groups_[static_cast<std::size_t>(g)].members; }
  const std::vector<int>& births(int v) const { return births_[static_cast<std::size_t>(v)]; }

  // Whether `v` may take `side` (1 mother, 2 father), and whether that needs
  // its whole open group to be swapped.
  bool may_take(int v, int side, bool& swap) const {
    swap = false;
    const int now = column(v);
    if (!now || now == side) return true;
    if (known(v)) return false;
    swap = true;
    return true;
  }

  // Groups to swap so that `dam` can be the mother and `sire` the father of one
  // child; ready is false if no arrangement allows it.
  struct Swaps { bool ready = true; std::vector<int> groups; };
  Swaps swaps(int dam, int sire) const {
    Swaps out;
    if (!any_) {
      out.ready = !(recorded(dam) == 2) && !(recorded(sire) == 1);
      return out;
    }
    bool first = false, second = false;
    out.ready = may_take(dam, 1, first) && may_take(sire, 2, second);
    if (!out.ready) return out;
    if (group(dam) && group(dam) == group(sire) && first != second) { out.ready = false; return out; }
    if (first) out.groups.push_back(group(dam));
    if (second && group(sire) != group(dam)) out.groups.push_back(group(sire));
    std::sort(out.groups.begin(), out.groups.end());
    return out;
  }

  // Whether these would be known as mother and father, were `child` theirs.
  bool settles(int child, int dam, int sire) const {
    return (dam > 0 && known(dam)) || (sire > 0 && known(sire)) ||
      (possible_ && ((unsexed(dam) && !possible_(child, dam, 2)) || (unsexed(sire) && !possible_(child, sire, 1))));
  }
  // The open groups that this would settle.
  std::vector<int> settled_by(int child, int dam, int sire) const {
    std::vector<int> out;
    if (settles(child, dam, sire)) for (int p : {dam, sire})
      if (!known(p) && group(p) && (out.empty() || out[0] != group(p))) out.push_back(group(p));
    return out;
  }

  // Swap the two columns of every child of an open group; returns the children.
  std::vector<int> swap_group(int g) {
    Group& row = groups_[static_cast<std::size_t>(g)];
    if (row.known()) throw std::logic_error("a role group with known roles cannot be swapped");
    std::vector<int> children;
    for (int v : row.members) {
      column_[static_cast<std::size_t>(v)] = 3 - column_[static_cast<std::size_t>(v)];
      children.insert(children.end(), births(v).begin(), births(v).end());
    }
    std::sort(children.begin(), children.end());
    children.erase(std::unique(children.begin(), children.end()), children.end());
    for (int c : children) std::swap(dam_[static_cast<std::size_t>(c)], sire_[static_cast<std::size_t>(c)]);
    return children;
  }

  void add(int child, int dam, int sire) {
    if (!any_) return;
    dam_[static_cast<std::size_t>(child)] = dam;
    sire_[static_cast<std::size_t>(child)] = sire;
    for (int side = 1; side <= 2; ++side) {
      const int p = side == 1 ? dam : sire;
      if (!unsexed(p)) continue;
      int& column = column_[static_cast<std::size_t>(p)];
      if (column && column != side) throw std::logic_error("a parent of unrecorded sex was added in both columns");
      column = side;
      births_[static_cast<std::size_t>(p)].push_back(child);
      if (!group(p)) {
        group_[static_cast<std::size_t>(p)] = new_group();
        groups_[static_cast<std::size_t>(group(p))].members.push_back(p);
      }
    }
    if (unsexed(dam) && unsexed(sire) && group(dam) != group(sire)) {
      int into = group(dam), from = group(sire);
      if (members(into).size() < members(from).size()) std::swap(into, from);
      Group& target = groups_[static_cast<std::size_t>(into)];
      Group& source = groups_[static_cast<std::size_t>(from)];
      for (int v : source.members) group_[static_cast<std::size_t>(v)] = into;
      target.members.insert(target.members.end(), source.members.begin(), source.members.end());
      for (std::size_t j = 0; j < target.anchors.size(); ++j) target.anchors[j] += source.anchors[j];
      free_group(from);
    }
    count_anchors(child, 1);
  }

  // Leave one child's links out.
  void remove(int child) {
    if (!any_) return;
    const int dam = dam_[static_cast<std::size_t>(child)], sire = sire_[static_cast<std::size_t>(child)];
    const int g = group(unsexed(dam) ? dam : sire);
    if (g) count_anchors(child, -1);
    dam_[static_cast<std::size_t>(child)] = sire_[static_cast<std::size_t>(child)] = 0;
    if (!g) return;
    for (int p : {dam, sire}) if (unsexed(p)) {
      auto& row = births_[static_cast<std::size_t>(p)];
      row.erase(std::find(row.begin(), row.end(), child));
    }
    if (unsexed(dam) && unsexed(sire)) {
      std::vector<int> part = connected(dam);
      if (std::find(part.begin(), part.end(), sire) == part.end()) {
        // Move the smaller part to a group of its own.
        if (2 * part.size() > members(g).size()) part = connected(sire);
        const int h = new_group();
        for (int v : part) group_[static_cast<std::size_t>(v)] = h;
        auto& rest = groups_[static_cast<std::size_t>(g)].members;
        rest.erase(std::remove_if(rest.begin(), rest.end(), [&](int v) { return group(v) == h; }), rest.end());
        groups_[static_cast<std::size_t>(h)].members = std::move(part);
        recount(g); recount(h);
      }
    }
    for (int p : {dam, sire}) if (unsexed(p) && births(p).empty()) {
      const int own = group(p);
      auto& row = groups_[static_cast<std::size_t>(own)].members;
      row.erase(std::find(row.begin(), row.end(), p));
      group_[static_cast<std::size_t>(p)] = 0; column_[static_cast<std::size_t>(p)] = 0;
      if (row.empty()) free_group(own);
    }
  }

  // The recorded evidence each role rests on.
  struct Row {
    int parent = 0, role = 0, basis = basis_open;
    int mate = 0;      // the parent of recorded sex, when that is the basis
    int child = 0;     // the child whose links carry the evidence
    int through = 0;   // the group member who is that child's other parent
    int mates = 0;     // separate parents of recorded sex that agree, group-wide
    int linked = 0;    // unsexed parents in the group
  };
  std::vector<Row> table() const {
    std::vector<Row> out;
    if (!any_) return out;
    for (std::size_t g = 1; g < groups_.size(); ++g) {
      const Group& row = groups_[g];
      if (row.members.empty()) continue;
      std::vector<int> mates, queue;
      std::vector<Row> rows(row.members.size());
      std::vector<std::pair<int, std::size_t>> index;
      for (std::size_t j = 0; j < row.members.size(); ++j) index.emplace_back(row.members[j], j);
      std::sort(index.begin(), index.end());
      const auto at = [&](int v) {
        return std::lower_bound(index.begin(), index.end(), std::make_pair(v, std::size_t{0}))->second;
      };
      for (int preferred : {basis_mate, basis_age, basis_supplied}) for (int v : row.members) {
        Row& mine = rows[at(v)];
        auto children = births(v);
        std::sort(children.begin(), children.end());
        for (int c : children) {
          const int other = this->dam(c) == v ? this->sire(c) : this->dam(c);
          const bool mate = other > 0 && !unsexed(other);
          if (preferred == basis_mate && mate) mates.push_back(other);
          if (mine.basis) continue;
          const bool holds = preferred == basis_mate ? mate :
            preferred == basis_age ? age_blocked(c) : supplied(c);
          if (!holds) continue;
          mine.basis = preferred; mine.mate = mate ? other : 0; mine.child = c; mine.through = v;
          queue.push_back(v);
        }
      }
      for (std::size_t j = 0; j < queue.size(); ++j) for (int c : births(queue[j])) {
        const int other = this->dam(c) == queue[j] ? this->sire(c) : this->dam(c);
        if (!unsexed(other) || rows[at(other)].basis) continue;
        rows[at(other)] = rows[at(queue[j])];
        queue.push_back(other);
      }
      std::sort(mates.begin(), mates.end());
      mates.erase(std::unique(mates.begin(), mates.end()), mates.end());
      for (int v : row.members) {
        Row& mine = rows[at(v)];
        mine.parent = v; mine.role = row.known() ? column(v) : 0;
        mine.mates = static_cast<int>(mates.size()); mine.linked = static_cast<int>(row.members.size());
        out.push_back(mine);
      }
    }
    std::sort(out.begin(), out.end(), [](const Row& a, const Row& b) { return a.parent < b.parent; });
    return out;
  }

 private:
  struct Group {
    std::vector<int> members;
    std::array<int, 3> anchors{{0, 0, 0}};   // children: mate of recorded sex, age limits, supplied
    bool known() const { return anchors[0] || anchors[1] || anchors[2]; }
  };
  std::vector<int> sex_;
  Possible possible_;
  std::vector<char> supplied_;
  bool any_ = false, valid_ = true;
  std::vector<int> dam_, sire_, group_, column_;
  std::vector<std::vector<int>> births_;   // children of each unsexed parent
  std::vector<Group> groups_;              // group 0 is unused
  std::vector<int> free_groups_;
  std::vector<int> mark_; int stamp_ = 0;

  int new_group() {
    if (!free_groups_.empty()) { const int g = free_groups_.back(); free_groups_.pop_back(); return g; }
    groups_.emplace_back();
    return static_cast<int>(groups_.size()) - 1;
  }
  void free_group(int g) { groups_[static_cast<std::size_t>(g)] = Group(); free_groups_.push_back(g); }

  // The recorded years rule out the swapped arrangement of this child's links.
  bool age_blocked(int child) const {
    if (!possible_) return false;
    const int d = dam(child), s = sire(child);
    return (unsexed(d) && !possible_(child, d, 2)) || (unsexed(s) && !possible_(child, s, 1));
  }
  std::array<int, 3> anchors(int child) const {
    const int d = dam(child), s = sire(child);
    return {{(unsexed(d) && s > 0 && !unsexed(s)) || (unsexed(s) && d > 0 && !unsexed(d)),
             age_blocked(child), supplied(child)}};
  }
  void count_anchors(int child, int sign) {
    const int d = dam(child), s = sire(child), g = group(unsexed(d) ? d : s);
    if (!g) return;
    const auto found = anchors(child);
    for (std::size_t j = 0; j < found.size(); ++j) groups_[static_cast<std::size_t>(g)].anchors[j] += sign * found[j];
  }
  void recount(int g) {
    groups_[static_cast<std::size_t>(g)].anchors = {{0, 0, 0}};
    for (int v : members(g)) for (int c : births(v))
      if (dam(c) == v || !unsexed(dam(c))) count_anchors(c, 1);
  }
  std::vector<int> connected(int start) {
    ++stamp_;
    std::vector<int> out{start};
    mark_[static_cast<std::size_t>(start)] = stamp_;
    for (std::size_t j = 0; j < out.size(); ++j) for (int c : births(out[j]))
      for (int p : {dam(c), sire(c)}) if (unsexed(p) && mark_[static_cast<std::size_t>(p)] != stamp_) {
        mark_[static_cast<std::size_t>(p)] = stamp_; out.push_back(p);
      }
    return out;
  }
};

// Whether one parent and child can fit recorded birth years, the parent's last
// possible year and one sex's hard age limits. INT_MIN marks a missing year.
inline bool years_allow(int child_lo, int child_hi, int parent_lo, int parent_hi,
                        int last, double min_age, double max_age) {
  const auto missing = [](int year) { return year == std::numeric_limits<int>::min(); };
  if (missing(child_lo) || missing(child_hi)) return true;
  if (missing(parent_lo) || missing(parent_hi)) return missing(last) || child_lo <= last;
  const long long latest = missing(last) ? child_hi : std::min(child_hi, last);
  if (latest < child_lo) return false;
  return latest - parent_lo >= static_cast<long long>(std::ceil(min_age)) &&
    static_cast<long long>(child_lo) - parent_hi <= static_cast<long long>(std::floor(max_age));
}

// Storage order used by the stored forest messages: a function of who the
// parents are and of recorded sex only, so swapping an open group never
// changes a stored message.
inline void forest_columns(const std::vector<int>& zero_based_sex, int& dam, int& sire) {
  const auto recorded = [&](int v) {
    const int sex = v > 0 ? zero_based_sex[static_cast<std::size_t>(v - 1)] : 0;
    return sex == 1 || sex == 2;
  };
  if ((dam > 0 && recorded(dam)) || (sire > 0 && recorded(sire))) return;
  if (dam <= 0 || (sire > 0 && sire < dam)) std::swap(dam, sire);
}

// What a child's last evaluation took from the roles of that moment, with the
// child's own links left out: a role that only they still settle is open to it.
struct Record {
  int revision = -1;                            // of the pedigree
  // Parents that only the roles ruled out: one or two, and whether by age (the
  // years the roles leave) rather than by a role itself.
  struct Refused { int first = 0, second = 0; bool by_age = false; };
  std::vector<Refused> refused;
  // Individuals whose roles, or years as the roles leave them, its questions
  // read: whether the role was settled, and the years when limits differ by sex.
  struct Read { int id = 0; bool known = false; int lo = 0, hi = 0; };
  std::vector<Read> read;
};
// A current parent set against a rival that a role had ruled out.
struct Reconsidered {
  int round = 0, child = 0, dam = 0, sire = 0, rival_dam = 0, rival_sire = 0;
  double lead_ln = std::numeric_limits<double>::quiet_NaN();
  int outcome = 0;   // 0 kept, 1 withdrawn, 2 other parents chosen
};

// The groups of the visit in progress, with the visited child's links left out.
inline thread_local const RoleGroups* active = nullptr;
struct Scope {
  const RoleGroups* previous;
  explicit Scope(const RoleGroups* groups) : previous(active) { active = groups; }
  ~Scope() { active = previous; }
};

}  // namespace pap_internal::role_groups
#endif
