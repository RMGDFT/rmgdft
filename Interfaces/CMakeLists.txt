add_library(Interfaces
WriteEshdf.cpp
WriteEshdfParallel.cpp
Wannier.cpp
)
include_directories("${RMG_SOURCE_DIR}/RMG/Headers/")
include_directories("${RMG_BINARY_DIR}/RMG/Headers/")

