#pragma once

#include "advpt/htgfile/VtkHtgFile.hpp"
#include "oktal/data/GridVector.hpp"
#include "oktal/octree/CellGrid.hpp"
#include "oktal/octree/CellOctree.hpp"

#include <filesystem>
#include <iterator>
#include <memory>
#include <ranges>

using AccessMode = decltype(HighFive::File::ReadOnly);

template <typename F>
concept ConstructsHighFiveFile = requires(const F &f, const AccessMode &a) {
  { HighFive::File(f, a) } -> std::same_as<HighFive::File>;
};

template <ConstructsHighFiveFile F>
inline HighFive::File makeH5File(const F &filename,
                                 const AccessMode &accessMode) {
  return HighFive::File(filename, accessMode);
}

template <typename F>
inline HighFive::File makeH5File(const F &filename,
                                 const AccessMode &accessMode)
  requires(!ConstructsHighFiveFile<F> &&
           ConstructsHighFiveFile<decltype(filename.string())>)
{
  return HighFive::File(filename.string(), accessMode);
}

namespace oktal::io::vtk {
void exportOctree(const CellOctree &octree,
                  const std::filesystem::path &filepath);

class CellGridExporter {
  CellGrid const *pGrid;
  advpt::htgfile::SnapshotHtgFile file;

  CellGridExporter(const CellGrid &grid, advpt::htgfile::SnapshotHtgFile file_)
      : pGrid(&grid), file(std::move(file_)) {}

  friend CellGridExporter exportCellGrid(const CellGrid &grid,
                                         const std::filesystem::path &filepath);

public:
  template <typename T>
  CellGridExporter &writeGridVector(const std::string &name,
                                    std::vector<T> data) {
    const auto &nodes = pGrid->octree().nodesStream();
    if (data.size() < nodes.size()) {
      const auto diff = nodes.size() - data.size();
      data.insert(data.cbegin(), diff, {0});
    }
    file.writeCellData<T>(name, data);
    return *this;
  }

  template <typename T, size_t Q>
  CellGridExporter &writeGridVector(const std::string &id,
                                    GridVectorView<const T, Q> vector) {
    const auto nodeRange = pGrid->octree().nodesStream();
    const auto number_of_nodes = pGrid->octree().numberOfNodes();
    const size_t storage_size = Q * number_of_nodes;
    // NOLINTNEXTLINE (cppcoreguidelines-avoid-c-arrays)
    const auto storage = std::make_unique_for_overwrite<T[]>(storage_size);
    if constexpr (Q == 1) {
      const T *vector_iterator = vector.data_handle();
      const std::span<T> storage_range(storage.get(), storage_size);
      for (auto [node, st] : std::ranges::zip_view(nodeRange, storage_range)) {
        if (node.isPhantom()) {
          st = {};
        } else {
          st = *vector_iterator;
          std::advance(vector_iterator, 1);
        }
      }
      file.writeCellData(id, static_cast<std::span<const T>>(storage_range));
    } else {
      size_t vector_index = 0;
      const advpt::htgfile::MdCellDataView<T, 2> cellDataView(
          storage.get(), number_of_nodes, Q);
      for (auto [i, node] : std::ranges::zip_view(
               std::views::iota(size_t(0), number_of_nodes), nodeRange)) {
        if (node.isPhantom()) {
          for (const auto j : std::views::iota(size_t(0), Q)) {
            cellDataView[i, j] = {};
          }
        } else {
          for (const auto j : std::views::iota(size_t(0), Q)) {
            cellDataView[i, j] = vector[vector_index, j];
          }
          ++vector_index;
        }
      }
      file.writeCellData(id, cellDataView);
    }
    return *this;
  }
};

[[nodiscard]] CellGridExporter
exportCellGrid(const CellGrid &grid, const std::filesystem::path &filepath);
}; // namespace oktal::io::vtk