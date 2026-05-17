#pragma once
#include "D3Q19.hpp"
#include "oktal/octree/CellGrid.hpp"

namespace oktal::lbm {

/**
 * @brief Helper struct to calculate the equilibrium function for a given cell
 *
 */
struct Equilibrium {
  static constexpr double at(size_t i, double rho, const Vec<double, 3> &u) {
    const Vec<double, 3> &c_i = D3Q19::CS.at(i);
    const double w_i = D3Q19::W.at(i);
    const double ci_dot_u = c_i[0] * u[0] + c_i[1] * u[1] + c_i[2] * u[2];
    const double u_sq = u[0] * u[0] + u[1] * u[1] + u[2] * u[2];

    constexpr double cs2 = D3Q19::C_S_SQ;
    constexpr double cs4 = cs2 * cs2;

    return w_i * rho *
           (1.0 + (ci_dot_u / cs2) + (ci_dot_u * ci_dot_u / (2.0 * cs4)) -
            (u_sq / (2.0 * cs2)));
  }
};

class InitializePdfs {
public:
  void operator()(CellGrid::CellView cell, D3Q19LatticeView pdfs,
                  GridVectorView<const double, 1> rho,
                  GridVectorView<const double, 3> u) {

    const size_t cellIdx{cell};

    const double local_rho = rho[cellIdx];
    const Vec<double, 3> local_u = {u[cellIdx, 0], u[cellIdx, 1],
                                    u[cellIdx, 2]};
    for (size_t i = 0; i < D3Q19::Q; ++i) {
      pdfs[cellIdx, i] = Equilibrium::at(i, local_rho, local_u);
    }
  }
};

class ComputeMacroscopicQuantities {
public:
  void operator()(CellGrid::CellView cell, D3Q19LatticeConstView pdfs,
                  GridVectorView<double, 1> rho, GridVectorView<double, 3> u) {
    const size_t cellIdx{cell};
    double density_sum = 0.0;
    oktal::Vec<double, 3> velocity_sums{};
    for (size_t i = 0; i < D3Q19::Q; ++i) {
      density_sum += pdfs[cellIdx, i];
      const Vec<double, 3> cs_i = D3Q19::CS.at(i);
      velocity_sums[0] += cs_i[0] * pdfs[cellIdx, i];
      velocity_sums[1] += cs_i[1] * pdfs[cellIdx, i];
      velocity_sums[2] += cs_i[2] * pdfs[cellIdx, i];
    }
    rho[cellIdx] = density_sum;
    // Check for division by zero
    if (density_sum < 1e-14) {
      u[cellIdx, 0] = u[cellIdx, 1] = u[cellIdx, 2] = 0.0;
    } else {
      u[cellIdx, 0] = velocity_sums[0] / density_sum;
      u[cellIdx, 1] = velocity_sums[1] / density_sum;
      u[cellIdx, 2] = velocity_sums[2] / density_sum;
    }
  }
};

class Collide {
public:
  Collide(const double omega) : relaxationRate_(omega) {}

  void operator()(CellGrid::CellView cell, D3Q19LatticeView pdfs,
                  GridVectorView<const double, 1> rho,
                  GridVectorView<const double, 3> u) const {
    const size_t cellIdx{cell};

    const double local_rho = rho[cellIdx];
    const Vec<double, 3> local_u = {u[cellIdx, 0], u[cellIdx, 1],
                                    u[cellIdx, 2]};

    for (size_t i = 0; i < D3Q19::Q; ++i) {
      const auto previous = pdfs[cellIdx, i];
      const double equilibriumTarget = Equilibrium::at(i, local_rho, local_u);

      pdfs[cellIdx, i] =
          previous + relaxationRate_ * (equilibriumTarget - previous);
    }
  }

private:
  double relaxationRate_;
};

class Stream {

public:
  void operator()(CellGrid::CellView cell, D3Q19LatticeView pdfsDst,
                  D3Q19LatticeConstView pdfsSrc) {
    const size_t currentCellIdx{cell};

    // Copy for center position (does not change)
    pdfsDst[currentCellIdx, 0] = pdfsSrc[currentCellIdx, 0];

    for (size_t i = 0; i < D3Q19::Q - 1; ++i) {
      const size_t k = i + 1; // IMPORTANT: index alignment
      const size_t neighborCellIdx = cell.neighbor(D3Q19::CS_NO_CENTER.at(i));
      pdfsDst[currentCellIdx, k] = pdfsSrc[neighborCellIdx, k];
    }
  }
};

} // namespace oktal::lbm