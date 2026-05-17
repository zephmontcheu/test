#include "oktal/io/VtkExport.hpp"
#include "oktal/lbm/D3Q19.hpp"
#include "oktal/lbm/LbmKernels.hpp"
#include "oktal/lbm/TaylorGreen.hpp"
#include "oktal/octree/CellGrid.hpp"
#include "oktal/octree/CellOctree.hpp"

#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>

using oktal::CellOctree;
using namespace oktal;

namespace {


void PrintUsage(const char *name) {
  std::cerr << "Usage: " << name << " <refinement-level> <output-directory>\n";
}

void initialise_flow (CellGrid &cell_grid, const lbm::TaylorGreen &tgv,
                      GridVector<double, 1> &rho, GridVector<double, 3> &u,
                      GridVector<double, 19> &f) {
  for (auto cell : cell_grid) {
    if (!cell.isValid()) {
      continue;
    }
    const Vec3D center = cell.center();
    // Assign analytical targets using TaylorGreen constants
    rho[cell.enumerationIndex()] = tgv.rho(center, 0.0);
    Vec3D u_init = tgv.u(center, 0.0);
    u.operator[](cell.enumerationIndex(), 0) = u_init[0];
    u.operator[](cell.enumerationIndex(), 1) = u_init[1];
    u.operator[](cell.enumerationIndex(), 2) = u_init[2];
  }

  // Initialize distribution functions given macroscopic values
  lbm::InitializePdfs initPdfs;
  for (auto cell : cell_grid) {
    if (!cell.isValid()) {
      continue;
    }
    initPdfs(cell, f.view(), rho.view(), u.view());
  }
}

void executeLbmStep(CellGrid &cell_grid,
                    lbm::ComputeMacroscopicQuantities &computeMacros,
                    const lbm::Collide &collide, lbm::Stream &stream,
                    GridVector<double, 19> &f, GridVector<double, 1> &rho,
                    GridVector<double, 3> &u, GridVector<double, 19> &ftmp) {
  for (auto cell : cell_grid) {
    if (cell.isValid()) {
      computeMacros(cell, f.const_view(), rho.view(), u.view());
    }
  }

  for (auto cell : cell_grid) {
    if (cell.isValid()) {
      collide(cell, f.view(), rho.const_view(), u.const_view());
    }
  }

  for (auto cell : cell_grid) {
    if (cell.isValid()) {
      stream(cell, ftmp.view(), f.const_view());
    }
  }

  // Ping-pong arrays
  std::swap(f, ftmp);
}

void exportResults(
    size_t step, double currentPhysicalTime, CellGrid &cell_grid,
    const lbm::TaylorGreen &tgv,
    lbm::ComputeMacroscopicQuantities &computeMacros, GridVector<double, 19> &f,
    GridVector<double, 1> &rho, GridVector<double, 3> &u,
    GridVector<double, 1> &uerr, const std::string &outputDirectory,
    const std::chrono::time_point<std::chrono::steady_clock> &start_time,
    size_t numSteps) {
  if (step > 0) {
    // Re-compute macros so we export visually consistent state
    for (auto cell : cell_grid) {
      if (cell.isValid()) {
        computeMacros(cell, f.const_view(), rho.view(), u.view());
      }
    }
  }

  // Compute the velocity error against the known analytical formula
  for (auto cell : cell_grid) {
    if (!cell.isValid()) {
      continue;
    }
    const size_t cellIdx = cell.enumerationIndex();
    Vec3D u_tgv = tgv.u(cell.center(), currentPhysicalTime);
    Vec3D u_sim{u.operator[](cellIdx, 0), u.operator[](cellIdx, 1),
                u.operator[](cellIdx, 2)};
    const double ex = u_sim[0] - u_tgv[0];
    const double ey = u_sim[1] - u_tgv[1];
    const double ez = u_sim[2] - u_tgv[2];
    uerr[cellIdx] = std::sqrt(ex * ex + ey * ey + ez * ez);
  }

  // Export VTK step directly passing the exact view templates for
  // successful type deduction
  const std::string vtkhdfOutput =
      outputDirectory + "/step" + std::to_string(step) + ".vtkhdf";
  io::vtk::exportCellGrid(cell_grid, vtkhdfOutput)
      .writeGridVector<double, 1>("rho", rho.const_view())
      .writeGridVector<double, 3>("u", u.const_view())
      .writeGridVector<double, 1>("uerr", uerr.const_view());

  // ETA progress logging in console
  const auto now_time = std::chrono::steady_clock::now();
  const std::chrono::duration<double> elapsed = now_time - start_time;
  const double steps_done = std::max(1.0, static_cast<double>(step));
  if (step > 0) {
    const double est_total =
        elapsed.count() / steps_done * static_cast<double>(numSteps);
    const double est_rem = est_total - elapsed.count();
    std::cout << "Step: " << step << " / " << numSteps
              << " | Est. remaining: " << est_rem << "s\n";
  }
}

void calculateError(
    CellGrid &cell_grid, const lbm::TaylorGreen &tgv, GridVector<double, 3> &u,
    const std::chrono::time_point<std::chrono::steady_clock> &start_time,
    size_t numSteps, double dt_conv, const std::string &outputDirectory) {
  const auto end_time = std::chrono::steady_clock::now();
  const std::chrono::duration<double> total_runtime = end_time - start_time;
  std::cout << "Simulation finished. Total runtime: " << total_runtime.count()
            << " seconds.\n";

  const double finalTime = static_cast<double>(numSteps) * dt_conv;
  double sum_uerr_x_sq = 0.0;
  double sum_utgv_x_sq = 0.0;
  double sum_uerr_y_sq = 0.0;
  double sum_utgv_y_sq = 0.0;

  for (auto cell : cell_grid) {
    if (!cell.isValid()) {
      continue;
    }
    const size_t cellIdx = cell.enumerationIndex();
    Vec3D u_tgv = tgv.u(cell.center(), finalTime);
    Vec3D u_sim{u.operator[](cellIdx, 0), u.operator[](cellIdx, 1),
                u.operator[](cellIdx, 2)};

    const double ex = u_sim[0] - u_tgv[0];
    const double ey = u_sim[1] - u_tgv[1];

    sum_uerr_x_sq += ex * ex;
    sum_utgv_x_sq += u_tgv[0] * u_tgv[0];

    sum_uerr_y_sq += ey * ey;
    sum_utgv_y_sq += u_tgv[1] * u_tgv[1];
  }

  const double ex_norm = std::sqrt(sum_uerr_x_sq / sum_utgv_x_sq);
  const double ey_norm = std::sqrt(sum_uerr_y_sq / sum_utgv_y_sq);

  std::cout << "Final relative error ex: " << ex_norm << "\n";
  std::cout << "Final relative error ey: " << ey_norm << "\n";

  std::ofstream errorFile(outputDirectory + "/errors.txt");
  if (errorFile.is_open()) {
    errorFile << ex_norm << " " << ey_norm << "\n";
  }
}


int runSimulation(size_t refinement_level, const std::string &outputDirectory) {
  const OctreeGeometry geom(Vec3D{0.0, 0.0, 0.0}, 2.0 * M_PI);
  auto cell_octree = CellOctree::createUniformGrid(geom, refinement_level);

  std::vector<Vec<std::ptrdiff_t, 3>> d3q19_neighborhood;
  d3q19_neighborhood.reserve(lbm::D3Q19::CS_NO_CENTER.size());
  for (const auto &v : lbm::D3Q19::CS_NO_CENTER) {
    d3q19_neighborhood.push_back({static_cast<std::ptrdiff_t>(v[0]),
                                  static_cast<std::ptrdiff_t>(v[1]),
                                  static_cast<std::ptrdiff_t>(v[2])});
  }

  auto cell_grid = CellGrid::create(cell_octree)
                       .neighborhood(d3q19_neighborhood)
                       .periodicityMapper(Torus{true, true, true})
                       .build();

  GridVector<double, 19> f(cell_grid);
  GridVector<double, 19> ftmp(cell_grid);
  GridVector<double, 1> rho(cell_grid);
  GridVector<double, 3> u(cell_grid);
  GridVector<double, 1> uerr(cell_grid);

  
  const double nu = 1.0 / 6.0;
  const lbm::TaylorGreen tgv(refinement_level, nu);

  initialise_flow(cell_grid, tgv, rho, u, f);

  lbm::ComputeMacroscopicQuantities computeMacros;
  const lbm::Collide collide(tgv.omega());
  lbm::Stream stream;

  const size_t numSteps = tgv.numberOfTimesteps();
  const double dt_conv = tgv.dt();

  const auto start_time = std::chrono::steady_clock::now();

  for (size_t step = 0; step <= numSteps; ++step) {
    const double currentPhysicalTime = static_cast<double>(step) * dt_conv;

    if (step % 50 == 0 || step == numSteps) {
      exportResults(step, currentPhysicalTime, cell_grid, tgv, computeMacros, f,
                   rho, u, uerr, outputDirectory, start_time, numSteps);
    }

     if (step == numSteps) {
      break;
    }

    executeLbmStep(cell_grid, computeMacros, collide, stream, f, rho, u, ftmp);
  }

  calculateError(cell_grid, tgv, u, start_time, numSteps, dt_conv,
                            outputDirectory);

  return EXIT_SUCCESS;
  

} 
}// namespace

/**
 * @brief Main entry point for the Taylor-Green Vortex (TGV) simulation.
 *
 * @param argc The number of command-line arguments.
 * @param argv The array of command-line argument strings.
 * @return int Returns EXIT_SUCCESS on successful completion, or EXIT_FAILURE on
 * error.
 *
 * This application sets up and runs a 3D Lattice Boltzmann Method (LBM)
 * simulation of a Taylor-Green Vortex. It parses arguments, initializes the
 * octree grid and PDFs, runs the collision-stream loop, occasionally exports
 * VTK data and error metrics, and finally computes and writes the overall
 * simulation error to a file.
 */
int main(int argc, char **argv) noexcept {
  try {
    // 1. Argument Parsing: Read the refinement level and output directory
    const std::span<char *> args(argv, static_cast<size_t>(argc));
    if (args.size() != 3) {
      std::cerr << "Error: Invalid number of arguments!\n";
      PrintUsage(args[0]);
      return EXIT_FAILURE;
    }

    size_t refinement_level = 0;
    try {
      char *endPtr = nullptr;
      const long rl = std::strtol(args[1], &endPtr, 10);
      if (*endPtr != '\0' || rl < 5) {
        std::cerr << "refinement-level must be an integer >= 5\n";
        return EXIT_FAILURE;
      }
      refinement_level = static_cast<size_t>(rl);
    } catch (...) {
      std::cerr << "Error parsing refinement-level\n";
      return EXIT_FAILURE;
    }

    const std::string outputDirectory = args[2];
    if (outputDirectory.empty()) {
      std::cerr << "output directory cannot be empty.\n";
      return EXIT_FAILURE;
    }
    std::filesystem::create_directories(outputDirectory);

    return runSimulation(refinement_level, outputDirectory);
  } catch (const std::exception &e) {
    std::cerr << "Unhandled exception: " << e.what() << "\n";
    return EXIT_FAILURE;
  } catch (...) {
    std::cerr << "Unknown unhandled exception!\n";
    return EXIT_FAILURE;
  }
}
