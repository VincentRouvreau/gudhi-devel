/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Vincent Rouvreau
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef INCLUDE_PERSISTENCE_HELPERS_H_
#define INCLUDE_PERSISTENCE_HELPERS_H_

#include <vector>
#include <utility>    // for std::pair

namespace Gudhi {

using Persistent_interval = std::pair<int, std::pair<double, double>>;
/*
 * Compare two intervals by dimension, then by length.
 */
struct cmp_intervals_by_dim_then_length {
  bool operator()(const Persistent_interval& p1, const Persistent_interval& p2)
  {
    if (std::get<0>(p1) == std::get<0>(p2)) {
      auto& i1 = std::get<1>(p1);
      auto& i2 = std::get<1>(p2);
      return std::get<1>(i1) - std::get<0>(i1) > std::get<1>(i2) - std::get<0>(i2);
    } else
      return (std::get<0>(p1) > std::get<0>(p2));
    // Why does this sort by decreasing dimension?
  }
};

}  // namespace Gudhi

#endif  // INCLUDE_PERSISTENCE_MATRIX_INTERFACE_H_
