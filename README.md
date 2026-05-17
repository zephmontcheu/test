# Oktal - Adaptive Octree Spatial Data Structure Library

A modern C++23 library for efficient spatial data organization and processing using adaptive octrees. Oktal provides high-performance cell-based octree structures with support for geometry operations, spatial queries, and VTK visualization.

## Features

- **Adaptive Octree Data Structure**: Efficient spatial partitioning using octrees with customizable resolution
- **Geometry Operations**: 3D bounding boxes, periodic boundary conditions, and vector operations
- **Spatial Queries**: Fast cell grid lookups and geometric intersections
- **Morton Indexing**: Space-filling curve indexing for improved cache locality
- **VTK Export**: Direct export to VTK format for visualization
- **Comprehensive Test Suite**: Extensive tests covering all major components
- **CMake Build System**: Modern build configuration with integrated testing

## Project Structure

```
include/                     # Public header files
├── oktal/                   # Library headers exposed to users
│   ├── data/
│   ├── geometry/
│   ├── io/
│   ├── lbm/
│   └── octree/
src/                         # Implementation files and library sources
├── geometry/
├── io/
├── octree/
├── src/                     # Nested implementation tree used by the build
└── CMakeLists.txt           # Main build configuration
apps/                        # Example applications
├── create-htgfile.cpp       # HTG file creation utility
└── poisson.cpp              # Poisson problem solver example
tests/                       # Test suite
├── task1/
├── task2/
├── task3/
├── task4/
└── task5/
clang_tidy.sh                # Static analysis helper script
```

## Requirements

- C++23 compliant compiler (GCC 14+, Clang 17+, or MSVC 17.4+)
- CMake 3.31 or higher
- External dependency: `advpt-helpers`
  - automatically downloaded and configured by CMake via `FetchContent`

## Building the Project

### Basic Build

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

### Build with Tests

Tests are enabled by default. To disable them:

```bash
cmake -DOKTAL_BUILD_TESTSUITE=OFF ..
```

### Run Tests

```bash
cd build
ctest
```

### Code Quality

Run static analysis with clang-tidy:

```bash
./clang_tidy.sh
```

## Development Status

- [x] Milestone 1: Core geometry and vector operations
- [x] Milestone 2: Box types and Morton indexing
- [x] Milestone 3: VTK export and basic octree
- [x] Milestone 4: Octree iteration and cursor operations
- [x] Milestone 5: Cell grid and Poisson solver

## Core Components

### Geometry Module
- `Box<T>`: Axis-aligned bounding box with scalar templates
- `PeriodicBox<T>`: Bounding box with periodic boundary conditions
- `Vec<T, N>`: Fixed-size N-dimensional vector type

### Octree Module
- `CellOctree<T>`: Main adaptive octree structure
- `CellGrid<T>`: Grid-based spatial partitioning
- `OctreeGeometry`: Geometric operations on octrees
- `MortonIndex`: Space-filling curve implementation for linearized indexing

### I/O Module
- `VtkExport`: Export octree and field data to VTK format for visualization

## Usage Example

```cpp
#include "oktal/octree/CellOctree.hpp"
#include "oktal/geometry/Box.hpp"

using namespace oktal;

// Create a bounding box
Box<double> domain({0, 0, 0}, {1, 1, 1});

// Create an octree with desired resolution
CellOctree<double> octree(domain, /* levels */);

// Perform spatial operations
// ... add your code here
```

## License

This is an educational project developed as part of Advanced Programming Techniques course at FAU.