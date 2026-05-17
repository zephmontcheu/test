#pragma once
#include "experimental/__p0009_bits/extents.hpp"
#include "experimental/__p0009_bits/layout_stride.hpp"
#include "experimental/__p0009_bits/mdspan.hpp"
#include <algorithm>
#include <array>
#include <concepts>
#include <cstring>
#include <experimental/mdspan>
#include <memory>
#include <oktal/octree/CellGrid.hpp>
#include <span>
#include <type_traits>
#include <utility>

namespace oktal {

template <typename T, std::size_t Q>
concept IsValidGridVector = std::semiregular<T> && (Q > 0);

template <typename T, std::size_t Q>
concept IsValidVectorView =
    std::is_default_constructible_v<T> && !std::is_reference_v<T> &&
    std::semiregular<std::remove_const<T>> && (Q > 0);

template <typename T, std::size_t Q>
  requires IsValidVectorView<T, Q>
using GridVectorViewExtent = std::conditional_t<
    Q == 1,
    std::experimental::extents<std::size_t, std::dynamic_extent>, // if Q == 1,
                                                                  // we only
                                                                  // need 1D
    std::experimental::extents<std::size_t, std::dynamic_extent,
                               Q>>; // else we have 2D with [dynamic][Q]

template <typename T, std::size_t Q>
  requires IsValidVectorView<T, Q>
using GridVectorView =
    std::experimental::mdspan<T, GridVectorViewExtent<T, Q>,
                              std::experimental::layout_left>;

template <typename T, std::size_t Q>
  requires IsValidGridVector<T, Q>
class GridVector {
public:
  using value_type = T;
  static constexpr std::size_t NUM_COMPONENTS = Q;

  GridVector(const CellGrid &cells)
      : allocSize_(cells.size() * NUM_COMPONENTS),
        // NOLINTNEXTLINE (cppcoreguidelines-avoid-c-arrays)
        data_(std::make_unique_for_overwrite<value_type[]>(allocSize())) {}

  GridVector(const GridVector &other)
      : allocSize_(other.allocSize_),
        // NOLINTNEXTLINE (cppcoreguidelines-avoid-c-arrays)
        data_(std::make_unique_for_overwrite<value_type[]>(allocSize())) {
    std::ranges::copy(std::span(other.data(), other.allocSize()), data());
  }

  GridVector &operator=(const GridVector &other) {
    if (&other != this) {
      const auto dataSrc =
          std::span<const value_type>(other.data(), other.allocSize());

      if (allocSize() > dataSrc.size()) {
        // NOLINTNEXTLINE (cppcoreguidelines-avoid-c-arrays)
        std::exchange(data_, std::make_unique_for_overwrite<value_type[]>(
                                 dataSrc.size()));
        allocSize_ = dataSrc.size();
      }

      std::ranges::copy(dataSrc, data());
    }
    return *this;
  }

  GridVector(GridVector &&other) noexcept
      : allocSize_(std::exchange(other.allocSize_, {})),
        data_(std::exchange(other.data_, {})) {}

  GridVector &operator=(GridVector &&other) noexcept {
    std::swap(allocSize_, other.allocSize_);
    std::swap(data_, other.data_);
    return *this;
  }

  ~GridVector() = default;

  [[nodiscard]]
  size_t allocSize() const {
    return allocSize_;
  }

  [[nodiscard]]
  const value_type *data() const {
    return data_.get();
  }

  [[nodiscard]]
  value_type *data() {
    return data_.get();
  }

  [[nodiscard]]
  GridVectorView<T, Q> view() {
    return GridVectorView<T, Q>{data(), allocSize_ / Q};
  }

  [[nodiscard]]
  GridVectorView<const T, Q> view() const {
    return GridVectorView<const T, Q>{data(), allocSize_ / Q};
  }

  [[nodiscard]]
  GridVectorView<const T, Q> const_view() const {
    return GridVectorView<const T, Q>{data(), allocSize_ / Q};
  }

  T &operator[](const size_t cellIdx)
    requires(Q == 1)
  {
    return data_[cellIdx];
  }

  const T &operator[](const size_t cellIdx) const
    requires(Q == 1)
  {
    return data_[cellIdx];
  }

  T &operator[](const size_t cellIdx, const size_t component)
    requires(Q > 1)
  {
    const size_t numCells = allocSize_ / Q;
    return data_[component * numCells + cellIdx];
  }

  const T &operator[](const size_t cellIdx, const size_t component) const
    requires(Q > 1)
  {
    const size_t numCells = allocSize_ / Q;
    return data_[component * numCells + cellIdx];
  }

  // Implicitly convert to views
  operator GridVectorView<T, Q>() { return this->view(); }
  operator GridVectorView<const T, Q>() const { return this->view(); }

private:
  std::size_t allocSize_ = 0uz;
  // NOLINTNEXTLINE (cppcoreguidelines-avoid-c-arrays)
  std::unique_ptr<value_type[]> data_ = {};
};

} // namespace oktal