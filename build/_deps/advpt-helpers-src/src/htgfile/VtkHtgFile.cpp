/// Copyright © 2025 Frederik Hennig <frederik.hennig@fau.de>
///
/// Permission is hereby granted, free of charge, to any person obtaining a copy
/// of this software and associated documentation files (the “Software”), to
/// deal in the Software without restriction, including without limitation the
/// rights to use, copy, modify, merge, publish, distribute, sublicense, and/or
/// sell copies of the Software, and to permit persons to whom the Software is
/// furnished to do so, subject to the following conditions:
///
/// The above copyright notice and this permission notice shall be included in
/// all copies or substantial portions of the Software.
///
/// THE SOFTWARE IS PROVIDED “AS IS”, WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
/// IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
/// FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
/// AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
/// LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
/// FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS
/// IN THE SOFTWARE.

#include "advpt/htgfile/VtkHtgFile.hpp"

#include <highfive/highfive.hpp>

#include <algorithm>
#include <functional>
#include <ranges>

namespace advpt::htgfile
{

  constexpr std::array VTKHDF_VERSION{2, 4};
  const std::string UNSTRUCTURED_GRID_TYPE = "HyperTreeGrid";

  constexpr auto TEMPORAL_TREE_DATA_SETS = {"XCoordinates",
                                            "YCoordinates",
                                            "ZCoordinates",
                                            "Descriptors",
                                            "Mask",
                                            "TreeIds",
                                            "NumberOfCellsPerTreeDepth",
                                            "DepthPerTree",
                                            "Part"};

  struct PrepareHyperTreeGridFile
  {

    using Self = PrepareHyperTreeGridFile;

    PrepareHyperTreeGridFile(HighFive::File file) : file_{std::move(file)} {}

    static HighFive::DataSetCreateProps
    withChunks(const std::vector<size_t>& cs)
    {
      HighFive::DataSetCreateProps props;
      auto chunks = std::ranges::to<std::vector<size_t>>(cs);
      props.add(HighFive::Chunking{chunks});
      return props;
    }

    Self &prepareGroups();
    Self &prepareHypertreeDatasets();
    Self &prepareStepsGroup();
    Self &addCellData(const std::string &id, const HighFive::DataType &dtype, const std::vector<size_t> &tensorShape);

    HighFive::File &file() { return file_; }

  private:
    HighFive::File file_;
  };

  auto PrepareHyperTreeGridFile::prepareGroups() -> Self &
  {
    auto root = file_.createGroup("VTKHDF");

    root.createAttribute("Version", VTKHDF_VERSION);
    root.createAttribute("Type", UNSTRUCTURED_GRID_TYPE);

    root.createAttribute("TransposedRootIndexing", std::int64_t(0));
    root.createAttribute("Dimensions", std::array<std::int64_t, 3>{2, 2, 2});
    root.createAttribute("BranchFactor", std::int64_t(2));

    root.createGroup("CellData");
    return *this;
  }

  auto PrepareHyperTreeGridFile::prepareHypertreeDatasets() -> Self &
  {
    auto root = file_.getGroup("VTKHDF");

    const HighFive::DataSpace ds1dUnlimited{
        std::vector<size_t>{0},
        std::vector<size_t>{HighFive::DataSpace::UNLIMITED}};
    auto chunks32 = withChunks({32});

    //  Coordinate arrays
    //  Will grow with each time step

    root.createDataSet<double>("XCoordinates", ds1dUnlimited, chunks32);
    root.createDataSet<double>("YCoordinates", ds1dUnlimited, chunks32);
    root.createDataSet<double>("ZCoordinates", ds1dUnlimited, chunks32);

    //  Tree Descriptors and Masks

    root.createDataSet<std::uint8_t>("Descriptors", ds1dUnlimited, chunks32);
    root.createDataSet<std::uint8_t>("Mask", ds1dUnlimited, chunks32);

    //  Indexing strucures

    root.createDataSet<std::int64_t>("DescriptorsSize", ds1dUnlimited, chunks32);
    root.createDataSet<std::int64_t>("DepthPerTree", ds1dUnlimited, chunks32);
    root.createDataSet<std::int64_t>("NumberOfDepths", ds1dUnlimited, chunks32);
    root.createDataSet<std::int64_t>("NumberOfCellsPerTreeDepth", ds1dUnlimited,
                                     chunks32);
    root.createDataSet<std::int64_t>("TreeIds", ds1dUnlimited, chunks32);
    root.createDataSet<std::int64_t>("NumberOfTrees", ds1dUnlimited, chunks32);
    root.createDataSet<std::int64_t>("NumberOfCells", ds1dUnlimited, chunks32);

    return *this;
  }

  auto PrepareHyperTreeGridFile::prepareStepsGroup() -> Self &
  {
    auto steps = file_.createGroup("VTKHDF/Steps");
    steps.createAttribute<int64_t>("NSteps", 0);

    const HighFive::DataSpace ds1dUnlimited{
        std::vector<size_t>{0},
        std::vector<size_t>{HighFive::DataSpace::UNLIMITED}};
    auto chunks32 = withChunks({32});

    steps.createDataSet<double>("Values", ds1dUnlimited, chunks32);

    for (const std::string dsetName : TEMPORAL_TREE_DATA_SETS)
    {
      steps.createDataSet<std::int64_t>(dsetName + "Offsets", ds1dUnlimited,
                                        chunks32);
    }

    steps.createGroup("CellDataOffsets");

    return *this;
  }

  auto PrepareHyperTreeGridFile::addCellData(const std::string &id,
                                             const HighFive::DataType &dtype,
                                             const std::vector<size_t> &tensorShape)
      -> Self &
  {
    auto cellData = file_.getGroup("VTKHDF/CellData");

    {

      std::vector<size_t> dspaceMin{0uz};
      std::vector<size_t> dspaceMax{HighFive::DataSpace::UNLIMITED};
      std::vector<size_t> chunks{32};
      for (auto shape : tensorShape)
      {
        dspaceMin.push_back(shape);
        dspaceMax.push_back(shape);
        chunks.push_back(shape);
      }
      const HighFive::DataSpace dspace{dspaceMin, dspaceMax};
      auto chunksAttr = withChunks(chunks);

      cellData.createDataSet(id, dspace, dtype, chunksAttr);
    }

    {
      const HighFive::DataSpace ds1dUnlimited{
          std::vector<size_t>{0},
          std::vector<size_t>{HighFive::DataSpace::UNLIMITED}};
      auto chunks32 = withChunks({32});

      auto cellDataOffsetsGroup = file_.getGroup("VTKHDF/Steps/CellDataOffsets");
      cellDataOffsetsGroup.createDataSet<std::int64_t>(id, ds1dUnlimited, chunks32);
    }

    return *this;
  }

  SnapshotHtgFile SnapshotHtgFile::create(const std::filesystem::path &filepath,
                                          const HyperTree &htree)
  {
    auto prepare =
        PrepareHyperTreeGridFile{
            HighFive::File(filepath.string(), HighFive::File::Truncate)}
            .prepareGroups()
            .prepareHypertreeDatasets();

    SnapshotHtgFile snapshot{prepare.file()};
    snapshot.pushTreeImpl(htree);
    return snapshot;
  }

  TemporalHtgFile TemporalHtgFileBuilder::build()
  {
    auto prepare =
        PrepareHyperTreeGridFile{
            HighFive::File(filepath_.string(), HighFive::File::Truncate)}
            .prepareGroups()
            .prepareHypertreeDatasets()
            .prepareStepsGroup();

    for (const auto &[id, spec] : cellData_)
    {
      const auto [dtype, tensorShape] = spec;
      prepare.addCellData(id, dtype, tensorShape);
    }

    return {prepare.file(),
            std::ranges::to<std::set<std::string>>(std::views::keys(cellData_))};
  }

  TemporalHtgFile::TemporalHtgFile(HighFive::File file,
                                   const std::set<std::string> &cellDataIds)
      : HtgFileCommon{std::move(file)}
  {
    for (const auto &dsetName : TEMPORAL_TREE_DATA_SETS)
    {
      treeDataOffsets_[dsetName] = 0;
    }

    for (const auto &dsetName : cellDataIds)
    {
      cellDataOffsets_[dsetName] = 0;
    }
  }

  auto TemporalHtgFile::beginTimestep(double timeValue) -> TimestepInterface
  {
    timesteps_++;

    auto steps = stepsGroup();

    auto nstepsAttr = steps.getAttribute("NSteps");
    nstepsAttr.write(timesteps_);

    appendToDataset1D(steps.getDataSet("Values"), timeValue);

    for (const auto &[dsetName, prevOffset] : treeDataOffsets_)
    {
      appendToDataset1D(steps.getDataSet(dsetName + "Offsets"), prevOffset);
    }

    auto cellDataOffsetsGroup = steps.getGroup("CellDataOffsets");
    for (const auto &[cellDataId, prevOffset] : cellDataOffsets_)
    {
      appendToDataset1D(cellDataOffsetsGroup.getDataSet(cellDataId), prevOffset);
    }

    return {this};
  }

  void HtgFileCommon::pushTreeImpl(const HyperTree &tree)
  {
    auto root = rootGroup();

    appendToDataset1D(root.getDataSet("XCoordinates"), std::span<const double>(tree.xCoords));
    appendToDataset1D(root.getDataSet("YCoordinates"), std::span<const double>(tree.yCoords));
    appendToDataset1D(root.getDataSet("ZCoordinates"), std::span<const double>(tree.zCoords));

    auto depth = static_cast<int64_t>(tree.nodesPerDepth.size());
    const int64_t descriptorSize = std::ranges::fold_left(
        tree.nodesPerDepth | std::views::take(depth - 1), 0L, std::plus{});
    const int64_t numberOfCells =
        std::ranges::fold_left(tree.nodesPerDepth, 0L, std::plus{});

    appendToDataset1D(root.getDataSet("Descriptors"), tree.descriptor);
    appendToDataset1D(root.getDataSet("Mask"), tree.mask);
    appendToDataset1D(root.getDataSet("DescriptorsSize"), descriptorSize);

    appendToDataset1D(root.getDataSet("DepthPerTree"), depth);
    appendToDataset1D(root.getDataSet("NumberOfDepths"), depth);
    appendToDataset1D(root.getDataSet("NumberOfCellsPerTreeDepth"),
                      tree.nodesPerDepth);
    appendToDataset1D(root.getDataSet("TreeIds"), std::int64_t(0));
    appendToDataset1D(root.getDataSet("NumberOfTrees"), std::int64_t(1));

    appendToDataset1D(root.getDataSet("NumberOfCells"), numberOfCells);
  }

  void TemporalHtgFile::updateTreeDataOffsets()
  {
    auto root = rootGroup();
    auto steps = stepsGroup();

    for (const std::string dsetName : TEMPORAL_TREE_DATA_SETS)
    {
      auto dset =
          root.getDataSet(dsetName == "Part" ? "NumberOfTrees" : dsetName);
      auto shape = dset.getDimensions();

      auto newOffset = std::int64_t(shape[0]);
      treeDataOffsets_[dsetName] = newOffset;

      auto offsetDset = steps.getDataSet(dsetName + "Offsets");
      offsetDset.select({currentTimestep()}, {1}).write(newOffset);
    }
  }

  void TemporalHtgFile::updateCellDataOffset(const std::string &cellDataId)
  {
    auto cellData = cellDataGroup();
    auto cellDataOffsetsGroup = stepsGroup().getGroup("CellDataOffsets");

    auto dset = cellData.getDataSet(cellDataId);
    auto shape = dset.getDimensions();

    auto newOffset = std::int64_t(shape[0]);
    cellDataOffsets_[cellDataId] = newOffset;

    auto offsetDset = cellDataOffsetsGroup.getDataSet(cellDataId);
    offsetDset.select({currentTimestep()}, {1}).write(newOffset);
  }

} // namespace advpt::htgfile