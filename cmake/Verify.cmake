# Run from outside the source and install trees. This catches applications
# that silently depend on the developer's own working directory.
cmake_minimum_required(VERSION 3.25)
foreach(_arg EXE DATA IMAGE)
    if(NOT IS_ABSOLUTE "${${_arg}}")
        message(FATAL_ERROR "Expected an absolute -D${_arg}=... argument")
    endif()
endforeach()
set(_sky "${DATA}/assets/sky")
file(STRINGS "${_sky}/checksums.sha256" _tiles)
list(LENGTH _tiles _count)
if(NOT _count EQUAL 5)
    message(FATAL_ERROR "Incorrect number of sky assets")
endif()
foreach(_line IN LISTS _tiles)
    if(NOT _line MATCHES "^([a-f0-9]+) +([a-z0-9_.]+)$")
        message(FATAL_ERROR "Invalid sky atlas checksum format")
    endif()
    set(_expected "${CMAKE_MATCH_1}")
    file(SHA256 "${_sky}/${CMAKE_MATCH_2}" _digest)
    if(NOT _digest STREQUAL _expected)
        message(FATAL_ERROR "Damaged sky atlas")
    endif()
endforeach()
foreach(_file assets/fonts/Inter-LICENSE.txt assets/fonts/SourceCodePro-LICENSE.md
              assets/sky/README.md shaders/geodesic.frag shaders/color.glsl shaders/sky.glsl shaders/corona.glsl shaders/plasma.frag
              shaders/clouds.frag shaders/reconstruct.frag shaders/strata.glsl shaders/thermal.glsl shaders/material.glsl
              docs/atmosphere.md
              shaders/normalize.frag shaders/annulus.frag
              shaders/collect.vert shaders/collect.frag shaders/mark.frag shaders/subray.frag shaders/quadrature.glsl
              licenses/ThirdParty.txt)
    if(NOT EXISTS "${DATA}/${_file}")
        message(FATAL_ERROR "Missing ${_file}")
    endif()
endforeach()
if(STATIC_RUNTIME)
    foreach(_lib sdl3 freetype libpng zlib)
        if(NOT EXISTS "${DATA}/licenses/${_lib}/copyright")
            message(FATAL_ERROR "Missing copyright notice for ${_lib}")
        endif()
    endforeach()
endif()
get_filename_component(_dir "${IMAGE}" DIRECTORY)
file(MAKE_DIRECTORY "${_dir}")
if(EXISTS "${IMAGE}")
    message(FATAL_ERROR "Expected a fresh capture path")
endif()
# On hosted Macs Apple's software renderer runs the GLSL integrator on
# the CPU. Allow a cold runner to compile the volume shaders and execute
# the transport checks, interaction sequence and final image readback.
set(_verification_seconds 1200)
if(APPLE)
    set(_verification_seconds 3600)
endif()
execute_process(
    COMMAND "${EXE}" --portable --validate --test-controls --size 640x360 --capture "${IMAGE}"
    WORKING_DIRECTORY "${_dir}"
    RESULT_VARIABLE _result TIMEOUT ${_verification_seconds})
if(NOT "${_result}" STREQUAL "0")
    message(FATAL_ERROR "Installed renderer exited with ${_result}")
endif()
file(READ "${IMAGE}" _header OFFSET 0 LIMIT 24 HEX)
file(SIZE "${IMAGE}" _bytes)
if(NOT _header STREQUAL "89504e470d0a1a0a0000000d494844520000028000000168" OR _bytes LESS 8192)
    message(FATAL_ERROR "Expected a 640 by 360 PNG from the installed application")
endif()
message(STATUS "Verified the installed application and captured a ${_bytes} byte frame")
