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

#pragma once

#include <highfive/highfive.hpp>

#include <filesystem>
#include <map>
#include <set>
#include <string>
#include <ranges>
#include <array>

#include <experimental/mdspan>

namespace advpt::htgfile
{

  // begin HyperTree
  struct HyperTree
  {
    std::array<double, 2> xCoords;
    std::array<double, 2> yCoords;
    std::array<double, 2> zCoords;
    std::vector<int64_t> nodesPerDepth;
    std::vector<uint8_t> descriptor;
    std::vector<uint8_t> mask;
  };
  //  end HyperTree

  // begin MdCellDataView
  template <size_t RANK>
  using MdCellDataExtents = std::experimental::dextents<size_t, RANK>;

  template <typename T, size_t RANK>
  using MdCellDataView = std::experimental::mdspan<T, MdCellDataExtents<RANK>, std::experimental::layout_right>;
  // end MdCellDataView

  class HtgFileCommon
  {
  protected:
    HtgFileCommon(HighFive::File file) : file_{std::move(file)} {}

    HighFive::File &file() { return file_; }
    HighFive::Group rootGroup() { return file_.getGroup("VTKHDF"); }
    HighFive::Group cellDataGroup() { return file_.getGroup("VTKHDF/CellData"); }
    HighFive::Group stepsGroup() { return file_.getGroup("VTKHDF/Steps"); }

    template <typename T>
    static void appendToDataset1D(HighFive::DataSet ds,
                                  const std::vector<T> &data)
    {
      auto shape = ds.getDimensions();
      auto startIdx = shape[0];
      shape[0] += data.size();
      ds.resize(shape);

      ds.select({startIdx}, {data.size()}).write(data);
    }

    template <typename T>
    static void appendToDataset1D(HighFive::DataSet ds,
                                  const std::span<const T> &data)
    {
      auto shape = ds.getDimensions();
      auto startIdx = shape[0];
      shape[0] += data.size();
      ds.resize(shape);

      ds.select({startIdx}, {data.size()}).write_raw(data.data());
    }

    template <typename T>
    static void appendToDataset1D(HighFive::DataSet ds, T value)
    {
      auto shape = ds.getDimensions();
      auto startIdx = shape[0];
      shape[0] += 1;
      ds.resize(shape);

      ds.select({startIdx}, {1}).write<T>(value);
    }

    template <typename T, size_t RANK>
    static void appendToDatasetMd(HighFive::DataSet ds, const MdCellDataView<T, RANK> &data)
    {
      const auto oldShape = ds.getDimensions();
      std::vector<std::size_t> newShape(oldShape);
      newShape[0] += data.extent(0);
      ds.resize(newShape);

      std::vector<std::size_t> selectStart{oldShape[0]};
      std::vector<std::size_t> selectSize{data.extent(0)};

      for (auto coord : std::views::iota(1uz, data.rank()))
      {
        selectStart.push_back(0uz);
        selectSize.push_back(data.extent(coord));
      }

      ds.select(selectStart, selectSize).write_raw<T>(data.data_handle());
    }

    void pushTreeImpl(const HyperTree &tree);

    template <typename T>
    void pushCellDataImpl(const std::string &id, const std::vector<T> &data);

    template <typename T, size_t RANK>
    void pushCellDataImpl(const std::string &id, const MdCellDataView<T, RANK> &data);

  private:
    HighFive::File file_;
  };

  //  begin SnapshotHtgFile
  class SnapshotHtgFile : HtgFileCommon
  {
  public:
    /**
     * Create a snapshot HTG file in the filesystem
     * and populate it with the given hyper tree.
     */
    static SnapshotHtgFile create(const std::filesystem::path &filepath, const HyperTree &htree);

    /**
     * Add a cell data array to an existing snapshot HTG file.
     */
    template <typename T>
    SnapshotHtgFile &writeCellData(const std::string &id, std::span<const T> data);
    //  end SnapshotHtgFile

    template <typename T>
    SnapshotHtgFile &writeCellData(const std::string &id, const std::vector<T> &data);

    //  begin writeMdCellData
    template <typename T>
    SnapshotHtgFile &writeCellData(const std::string &id, MdCellDataView<T, 2> data);
    //  end writeMdCellData

  private:
    SnapshotHtgFile(HighFive::File file) : HtgFileCommon(std::move(file)) {}
  };

  class TemporalHtgFile;

  class TemporalHtgFileBuilder
  {
  private:
    using CellDataSpec = std::tuple<HighFive::DataType, std::vector<size_t>>;

  public:
    using Self = TemporalHtgFileBuilder;

    explicit TemporalHtgFileBuilder(std::filesystem::path fp)
        : filepath_{std::move(fp)} {}

    template <typename T>
    Self &addCellData(const std::string &id)
    {
      const CellDataSpec spec{HighFive::create_datatype<T>(), {}};
      cellData_.insert({id, spec});
      return *this;
    }

    template <typename T>
    Self &addCellData(const std::string &id, const std::vector<size_t> &tensorShape)
    {
      const CellDataSpec spec{HighFive::create_datatype<T>(), tensorShape};
      cellData_.insert({id, spec});
      return *this;
    }

    TemporalHtgFile build();

  private:
    std::filesystem::path filepath_;
    std::map<std::string, CellDataSpec> cellData_;
  };

  /**
   * @brief Interface to a VTKHDF HyperTreeGrid file.
   */
  class TemporalHtgFile : HtgFileCommon
  {
  public:
    static TemporalHtgFileBuilder create(const std::filesystem::path &fp)
    {
      return TemporalHtgFileBuilder{fp};
    };

    class TimestepInterface
    {
    public:
      using Self = TimestepInterface;

      Self &writeTree(const HyperTree &tree)
      {
        owner_->updateTreeDataOffsets();
        owner_->pushTreeImpl(tree);
        return *this;
      };

      template <typename T>
      Self &writeCellData(const std::string &id, const std::vector<T> &data)
      {
        owner_->updateCellDataOffset(id);
        owner_->pushCellDataImpl(id, data);
        return *this;
      }

      template <typename T, size_t RANK>
      Self &writeCellData(const std::string &id, const MdCellDataView<T, RANK> &data)
      {
        owner_->updateCellDataOffset(id);
        owner_->pushCellDataImpl<T, RANK>(id, data);
        return *this;
      }

    private:
      TimestepInterface(TemporalHtgFile *owner) : owner_{owner} {}
      friend class TemporalHtgFile;

      TemporalHtgFile *owner_;
    };

    TimestepInterface beginTimestep(double timeValue);

  private:
    friend class TemporalHtgFileBuilder;

    TemporalHtgFile(HighFive::File file, const std::set<std::string> &cellDataIds);

    size_t currentTimestep() const
    {
      if (timesteps_ == 0)
      {
        throw std::logic_error{"Cannot get time step index - `beginTimestep` has "
                               "not been called yet"};
      }

      return timesteps_ - 1;
    }

    void updateTreeDataOffsets();
    void updateCellDataOffset(const std::string &cellDataId);

    size_t timesteps_{0};
    std::map<std::string, std::int64_t> treeDataOffsets_;
    std::map<std::string, std::int64_t> cellDataOffsets_;
  };

  template <typename T>
  inline SnapshotHtgFile &
  SnapshotHtgFile::writeCellData(const std::string &id,
                                 const std::vector<T> &data)
  {
    auto cellData = cellDataGroup();
    cellData.createDataSet(id, data);
    return *this;
  }

  template <typename T>
  inline SnapshotHtgFile &
  SnapshotHtgFile::writeCellData(const std::string &id,
                                 std::span<const T> data)
  {
    auto cellData = cellDataGroup();
    auto dset = cellData.createDataSet<T>(id, HighFive::DataSpace{data.size()});
    dset.write_raw(data.data());
    return *this;
  }

  template <typename T>
  inline SnapshotHtgFile &SnapshotHtgFile::writeCellData(const std::string &id, MdCellDataView<T, 2> data)
  {
    auto cellData = cellDataGroup();
    const std::vector< size_t > shape {data.extent(0), data.extent(1)};
    auto dset = cellData.createDataSet<T>(id, HighFive::DataSpace{shape});
    dset.write_raw(data.data_handle());
    return *this;
  }

  template <typename T>
  inline void HtgFileCommon::pushCellDataImpl(const std::string &id,
                                              const std::vector<T> &data)
  {

    auto cellData = cellDataGroup();
    appendToDataset1D(cellData.getDataSet(id), data);
  }

  template <typename T, size_t RANK>
  inline void HtgFileCommon::pushCellDataImpl(const std::string &id, const MdCellDataView<T, RANK> &data)
  {
    auto cellData = cellDataGroup();
    appendToDatasetMd<T, RANK>(cellData.getDataSet(id), data);
  }

} // namespace advpt::htgfile