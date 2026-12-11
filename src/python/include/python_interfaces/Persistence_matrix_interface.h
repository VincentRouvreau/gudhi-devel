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
#include <utility>  // for std::pair
#include <algorithm>  // for std::sort
#include <cstdlib>
#include <stdexcept>
#ifdef DEBUG_TRACES
#include <iostream>
#endif

#include <gudhi/Matrix.h>
#include <gudhi/persistence_matrix_options.h>
#include <python_interfaces/persistence_helpers.h>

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
  using Vertex_handle = typename FilteredComplex::Vertex_handle;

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
  
  std::vector<Persistent_interval> get_persistence()
  {
    std::vector<Persistent_interval> persistence;
    auto const& persistent_pairs = Base::get_current_barcode();
    int barcode_index = 0;
    persistence.reserve(persistent_pairs.size());
    for (auto pair : persistent_pairs) {
#ifdef DEBUG_TRACES
      std::clog << "barcode_index = " << barcode_index << " - birth " << pair.birth << " - death " << pair.death <<
        "\n";
#endif
      Filtration_value birth = get_filtration_from_key(pair.birth);
      Filtration_value death = get_filtration_from_key(pair.death);
      if (death - birth > min_persistence_) {
        persistence.emplace_back(pair.dim,std::make_pair(birth, death));
        id_to_barcode_index_.push_back(barcode_index);
      }
      barcode_index++;
    }
    return persistence;
  }

  
  std::vector<std::vector<Vertex_handle>> representative_cycle(std::size_t persistence_index) {
    auto const& persistent_pairs = Base::get_current_barcode();
    // Explicit use of .at() for an exception to be thrown in case index out of range
    auto bar = persistent_pairs[id_to_barcode_index_.at(persistence_index)];
#ifdef DEBUG_TRACES
    std::clog << "persistence_index " << persistence_index << " - barcode_index " <<
      id_to_barcode_index_[persistence_index] << " - birth " << bar.birth << " - death " << bar.death << "\n";
#endif
    update_representative_cycle(bar);
    auto representative_cycle = get_representative_cycle(bar);
    std::vector<std::vector<Vertex_handle>> cycle;
    cycle.reserve(representative_cycle.size());
    for (auto simplex_key : representative_cycle) {
      Simplex_handle sh = stptr_->simplex(simplex_key);
      if (sh != stptr_->null_simplex()) {
        cycle.emplace_back(stptr_->simplex_vertex_range(sh).begin(), stptr_->simplex_vertex_range(sh).end());
      }
    }
    return cycle;
  }

 private:
  // A copy
  FilteredComplex* stptr_;
  Filtration_value min_persistence_;
  std::vector<int> id_to_barcode_index_;
};

}  // namespace persistence_matrix

}  // namespace Gudhi

#endif  // INCLUDE_PERSISTENCE_MATRIX_INTERFACE_H_
