# Load after the platform defaults, which assume separate ar and ranlib binaries.
set(CMAKE_CXX_ARCHIVE_CREATE "\"${ZIG_DRIVER}\" ar qc <TARGET> <OBJECTS>")
set(CMAKE_CXX_ARCHIVE_APPEND "\"${ZIG_DRIVER}\" ar q <TARGET> <OBJECTS>")
set(CMAKE_CXX_ARCHIVE_FINISH "\"${ZIG_DRIVER}\" ranlib <TARGET>")
