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

#include <algorithm>
#include <cmath>
#include <concepts>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <ranges>
#include <source_location>
#include <sstream>
#include <string>
#include <string_view>
#include <chrono>
#include <span>

namespace advpt::testing
{

  namespace printing
  {
    std::string format_range(const std::ranges::range auto &range)
    {
      std::stringstream str;
      str << "[";
      bool first = true;
      for (auto x : range)
      {
        if (!first)
        {
          str << ", ";
        }
        else
        {
          first = false;
        }
        str << std::format("{}", x);
      }
      str << "]";
      return str.str();
    }

    std::string format_range(const auto &not_a_range)
    {
      std::stringstream str;
      str << not_a_range;
      return str.str();
    }

  } // namespace printing

  class AssertionError : public std::exception
  {
  public:
    AssertionError(const std::string &msg, const std::source_location &loc)
    {
      std::stringstream err;
      err << "Assertion failed: " << msg << "\n"
          << "    At " << loc.file_name() << '(' << loc.line() << ':'
          << loc.column() << ")\n"
          << "    in function `" << loc.function_name() << "`" << "\n";
      msg_ = err.str();
    }

    [[nodiscard]] const char *what() const noexcept override { return msg_.c_str(); }

  private:
    std::string msg_;
  };

  class TestsRunner
  {
  public:
    using TestFunction = std::function<void()>;

    TestsRunner(
        std::initializer_list<std::tuple<std::string, TestFunction>> init_list)
    {
      for (const auto &[k, v] : init_list)
      {
        tests_[k] = v;
      }
    }

    int runTest(const std::string &id)
    {
      if (auto func = tests_.find(id); func != tests_.end())
      {
        try
        {
          (std::get<1>(*func))();
          return EXIT_SUCCESS;
        }
        catch (const AssertionError &err)
        {
          std::clog << err.what();
          return 1;
        }
      }
      else
      {
        std::clog << "Invalid test ID: " << id << "\n";
        return 2;
      }
    }

    int run(int argc, char **argv)
    {
      const std::span< char * > args(argv, size_t(argc));

      if (args.size() < 2)
      {
        std::clog << "No test ID was provided\n";
        std::exit(2);
      }

      const std::string testId{args[1]};
      return runTest(testId);
    }

  private:
    std::map<std::string, TestFunction> tests_;
  };

  /** Unique temporary directories */
  inline std::filesystem::path tmp_dir()
  {
    const auto now = std::chrono::steady_clock::now();
    const auto dirname = std::format("advpt-testing-{}", now.time_since_epoch().count());
    const auto tmpDir = std::filesystem::temp_directory_path() / dirname;
    std::filesystem::create_directories(tmpDir);
    return tmpDir;
  }

  /**
   * Invalid API
   */

  inline void invalid_api(
      const std::string_view which,
      const std::source_location loc = std::source_location::current())
  {
    throw AssertionError(std::format("API not implemented correctly: {}", which),
                         loc);
  }

  /**
   * Disabled compilation
   */

  inline void dont_compile(
      const std::source_location loc = std::source_location::current())
  {
    throw AssertionError("Compilation of this test was disabled. "
                         "Set the corresponding test macro to `true` to enable it.",
                         loc);
  }

  /**
   * Boolean assertions
   */

  inline void assert_true(bool cond, const std::source_location loc =
                                         std::source_location::current())
  {
    if (!cond)
    {
      throw AssertionError{
          std::format("Assertion failed: Condition was false, expected true"),
          loc};
    }
  }

  inline void assert_false(bool cond, const std::source_location loc =
                                          std::source_location::current())
  {
    if (cond)
    {
      throw AssertionError{
          std::format("Assertion failed: Condition was true, expected false"),
          loc};
    }
  }

  /**
   * Exception raising
   */

  template <typename TException>
  void throws(const std::function<void()> &func,
              const std::source_location loc = std::source_location::current())
  {
    bool caught{false};

    //  NOLINTBEGIN(bugprone-empty-catch)
    try
    {
      func();
    }
    catch (const TException &)
    {
      caught = true;
    }
    catch (const std::exception &)
    {
    }
    //  NOLINTEND(bugprone-empty-catch)

    if (!caught)
    {
      throw AssertionError(
          "Expected an exception, but none (or the wrong type) was thrown", loc);
    }
  }

  /**
   * (In)equality assertions
   */

  template <std::equality_comparable T>
  void assert_equal(
      const T &actual, const T &desired,
      const std::source_location loc = std::source_location::current())
  {
    if (actual != desired)
    {
      throw AssertionError(
          std::format("Values were not equal. Actual: {}, Desired: {}",
                      printing::format_range(actual),
                      printing::format_range(desired)),
          loc);
    }
  }

  template <std::equality_comparable T>
  void assert_inequal(
      const T &left, const T &right,
      const std::source_location loc = std::source_location::current())
  {
    if (left == right)
    {
      throw AssertionError(std::format("{} was equal to {}",
                                       printing::format_range(left),
                                       printing::format_range(right)),
                           loc);
    }
  }

  template <std::totally_ordered T>
  void assert_less(
      const T &left, const T &right,
      const std::source_location loc = std::source_location::current())
  {
    if (!(left < right))
    {
      throw AssertionError(std::format("{} not less than {}",
                                       printing::format_range(left),
                                       printing::format_range(right)),
                           loc);
    }
  }

  template <std::totally_ordered T>
  void assert_greater(
      const T &left, const T &right,
      const std::source_location loc = std::source_location::current())
  {
    if (!(left > right))
    {
      throw AssertionError(std::format("{} not greater than {}",
                                       printing::format_range(left),
                                       printing::format_range(right)),
                           loc);
    }
  }

  template <std::totally_ordered T>
  void assert_less_equal(
      const T &left, const T &right,
      const std::source_location loc = std::source_location::current())
  {
    if (!(left <= right))
    {
      throw AssertionError(std::format("{} not less than or equal to {}",
                                       printing::format_range(left),
                                       printing::format_range(right)),
                           loc);
    }
  }

  template <std::totally_ordered T>
  void assert_greater_equal(
      const T &left, const T &right,
      const std::source_location loc = std::source_location::current())
  {
    if (!(left >= right))
    {
      throw AssertionError(std::format("{} not greater than or equal to {}",
                                       printing::format_range(left),
                                       printing::format_range(right)),
                           loc);
    }
  }

  /**
   * (In)equality assertions on ranges
   */

  template <std::ranges::range R1, std::ranges::range R2>
    requires(std::equality_comparable_with<std::ranges::range_value_t<R1>,
                                           std::ranges::range_value_t<R2>>)
  void assert_range_equal(
      const R1 &actual, const R2 &desired,
      const std::source_location loc = std::source_location::current())
  {
    if (!std::ranges::equal(actual, desired))
    {
      throw AssertionError(
          std::format("Ranges were not equal. Actual: {}, Desired: {}",
                      printing::format_range(actual),
                      printing::format_range(desired)),
          loc);
    }
  }

  template <std::ranges::range R1, std::ranges::range R2>
    requires(std::equality_comparable_with<std::ranges::range_value_t<R1>,
                                           std::ranges::range_value_t<R2>>)
  void assert_range_inequal(
      R1 actual, R2 desired,
      const std::source_location loc = std::source_location::current())
  {
    if (std::ranges::equal(actual, desired))
    {
      throw AssertionError(std::format("{} was equal to {}",
                                       printing::format_range(actual),
                                       printing::format_range(desired)),
                           loc);
    }
  }

  /**
   * Floating point near-equality assertions
   */

  class with_tolerance
  {
  private:
    double atol;
    double rtol;

    template <std::floating_point T>
    bool isclose(T actual, T desired) const
    {
      T tolerance{T(atol) + T(rtol) * std::abs(desired)};
      return std::abs(actual - desired) <= tolerance;
    }

    [[noreturn]] void fail_not_close(auto &actual, auto &desired,
                                     const std::source_location loc) const
    {
      throw AssertionError(
          std::format(
              "Values not equal to atol={}, rtol={}. Actual: {}, Desired: {}",
              atol, rtol, printing::format_range(actual),
              printing::format_range(desired)),
          loc);
    }

  public:
    with_tolerance(double atol, double rtol) : atol{atol}, rtol{rtol} {}

    template <std::floating_point T>
    void assert_close(
        T actual, T desired,
        const std::source_location loc = std::source_location::current()) const
    {
      if (!isclose(actual, desired))
      {
        fail_not_close(actual, desired, loc);
      }
    }

    template <std::ranges::range R1, std::ranges::range R2>
      requires(std::floating_point<std::ranges::range_value_t<R1>> &&
               std::same_as<std::ranges::range_value_t<R1>,
                            std::ranges::range_value_t<R2>>)
    void assert_allclose(
        const R1 &actual, const R2 &desired,
        const std::source_location loc = std::source_location::current()) const
    {

      const bool do_fail = std::ranges::any_of(
          std::ranges::zip_view(actual, desired), [this](auto t) -> bool
          {
          auto [act, des] = t;
          return !this->isclose(act, des); });

      if (do_fail)
      {
        fail_not_close(actual, desired, loc);
      }
    }
  };

  template <std::floating_point T>
  inline void
  assert_close(T actual, T desired,
               const std::source_location loc = std::source_location::current())
  {
    with_tolerance(0.0, 1e-7).assert_close(actual, desired, loc);
  }

  template <std::ranges::range R1, std::ranges::range R2>
    requires(std::floating_point<std::ranges::range_value_t<R1>> &&
             std::same_as<std::ranges::range_value_t<R1>,
                          std::ranges::range_value_t<R2>>)
  void assert_allclose(
      const R1 &actual, const R2 &desired,
      const std::source_location loc = std::source_location::current())
  {
    with_tolerance(0.0, 1e-7).assert_allclose(actual, desired, loc);
  }

} // namespace advpt::testing