#pragma once
#include "tile_dim.hpp"
#include "tile_coord.hpp"
#include <algorithm>
#include <cmath>
#include <cstddef>

namespace gpu {

template<typename Scalar>
class tiled_matrix {
public:
    tiled_matrix(Scalar* host_ptr, int rows, int cols, int ld, tile_dim d);

    tile_dim tile_dimensions();

    tile_dim tile_dimensions(tile_coord t_coord);

    int rows();
    int cols();

    int leading_dim();

    Scalar* data();

    // 64 bit: the offset can exceed 2^31 elements
    std::ptrdiff_t tile_offset(tile_coord t_coord);

    Scalar* tile_data(tile_coord tile);

    int num_tiles_row();
    int num_tiles_col();

private:
    Scalar* ptr;
    int n_rows;
    int n_cols;
    int ld;
    tile_dim tile;

    int n_tiles_row;
    int n_tiles_col;

    tile_dim short_tile;

    int actual_size(int n_tiles, int tile_id, int tile_length, int tile_remainder);
};

}
