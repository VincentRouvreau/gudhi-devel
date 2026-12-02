/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Vincent Rouvreau
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef INCLUDE_PERSISTENCE_MATRIX_INTERFACE_H_
#define INCLUDE_PERSISTENCE_MATRIX_INTERFACE_H_

#include <vector>
#include <tuple>
#include <algorithm>  // for sort

#include <gudhi/Matrix.h>
#include <gudhi/persistence_matrix_options.h>
//#include <python_interfaces/persistence_helpers.h>

using Gudhi::persistence_matrix::Default_options;
using Gudhi::persistence_matrix::Column_types;

struct RU_rep_cycles_options : Default_options<Column_types::INTRUSIVE_LIST, true> 
{
  static const bool can_retrieve_representative_cycles = true;
  static const bool has_column_pairings = true;
};

struct Chain_rep_cycles_options : Default_options<Column_types::INTRUSIVE_LIST, true> 
{
  static const bool can_retrieve_representative_cycles = true;
  static const bool is_of_boundary_type = false;
  static const bool has_column_pairings = true;
};

using RU_matrix = Gudhi::persistence_matrix::Matrix<RU_rep_cycles_options>;
using Chain_matrix = Gudhi::persistence_matrix::Matrix<Chain_rep_cycles_options>;
using Persistence_interval_id = std::tuple<int, std::pair<double, double>, int>;

namespace Gudhi {

namespace persistence_matrix {

template <class FilteredComplex>
class Persistence_matrix_interface
    : public Gudhi::persistence_matrix::Matrix<RU_rep_cycles_options>
{
 private:
  using Base = Gudhi::persistence_matrix::Matrix<RU_rep_cycles_options>;
  using Simplex_key = typename FilteredComplex::Simplex_key;
  using Simplex_handle = typename FilteredComplex::Simplex_handle;
  using Filtration_value = typename FilteredComplex::Filtration_value;

  Filtration_value get_filtration_from_key(Simplex_key key) const {
    Filtration_value filt = std::numeric_limits<Filtration_value>::infinity();
    if (key != Base::Bar::inf) {
      Simplex_handle sh = stptr_->simplex(key);
      if (sh != stptr_->null_simplex()) {
        filt = stptr_->filtration(sh);
      }
    }
    return filt;
  }
 public:
  Persistence_matrix_interface(FilteredComplex& stptr)
      : Base(stptr.num_simplices()), stptr_(&stptr) { }
      
  void compute_persistence(Filtration_value min_persistence) {
    // store min_persistence
    min_persistence_ = min_persistence;
    //filling the matrices with the boundary matrix computed from the simplex tree
    Simplex_key id = 0;
    for (auto sh : stptr_->filtration_simplex_range()) {
      //identifying the simplex such that the IDs are strictly increasing in the order of filtration.
      stptr_->assign_key(sh, id++);
    
      //creating boundaries
      std::vector<Simplex_key> boundary;
      for (auto b : stptr_->boundary_simplex_range(sh)) {
        boundary.push_back(stptr_->key(b));
      }
      //boundaries have to be ordered
      std::sort(boundary.begin(), boundary.end());
    
      //insertion in the matrices, the id is continuously increasing from 0 so no need to give it as an argument.
      this->insert_boundary(boundary);
    }
  }
  
  std::vector<Persistence_interval_id> get_persistence()
  {
    std::vector<Persistence_interval_id> persistence;
    auto const& persistent_pairs = Base::get_current_barcode();
    int bar_id = 0;
    persistence.reserve(persistent_pairs.size());
    for (auto pair : persistent_pairs) {
      Filtration_value birth = get_filtration_from_key(pair.birth);
      Filtration_value death = get_filtration_from_key(pair.death);
      if (death - birth > min_persistence_)
        persistence.emplace_back(std::make_tuple(pair.dim,std::make_pair(birth, death), bar_id));
      bar_id++;
    }
    // Custom sort and output persistence
    /*cmp_intervals_by_dim_then_length cmp;
    std::sort(std::begin(persistence), std::end(persistence), cmp);*/
    return persistence;
  }

  
  void get_representative_cycle(int bar_id) {
    auto const& persistent_pairs = Base::get_current_barcode();
    update_representative_cycle(persistent_pairs[bar_id]);
    auto rc = get_all_representative_cycles();
    for (auto cycle : rc) {
      // cycle[0] gives the row index of a simplex in the cycle
      // because the simplices where indexed from 0 continuously, the simplex represented by the row index cycle[0] is
      // the same simplex represented by the column at position cycle[0] in RU
      // that is why `this->get_column_dimension(cycle[0])` gives us the dimension of the simplex for RU_matrix
      //
      // for the chain matrix, the row index will always represent a simplex ID. So,
      // `this->get_column_dimension(this->get_column_with_pivot(cycle[0]))` will always work to get the dimension
      // of the simplex. But in this particular case, because of the simplex indexation and the fact that no swap
      // occurred, this->get_column_with_pivot(cycle[0]) == cycle[0] and so `this->get_column_dimension(cycle[0])` also works.
      std::cout << this->get_column_dimension(cycle[0]);
      std::cout << "-cycle: ";
      for (auto index : cycle) {
        std::cout << index << ", ";
      }
      std::cout << "\n";
    }

  }

 private:
  // A copy
  FilteredComplex* stptr_;
  Filtration_value min_persistence_;
};

}  // namespace persistence_matrix

}  // namespace Gudhi

#endif  // INCLUDE_PERSISTENCE_MATRIX_INTERFACE_H_
