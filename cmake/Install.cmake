# Keep the executable and its read-only resources relocatable. SDL_GetBasePath()
# resolves to the executable directory on Windows/Linux, or Contents/Resources
# inside a macOS application bundle.
include_guard(GLOBAL)

set(_umbra_icon "${PROJECT_SOURCE_DIR}/assets/umbra.png")
if(APPLE)
    set_target_properties(umbra PROPERTIES
        OUTPUT_NAME Umbra
        MACOSX_BUNDLE TRUE
        MACOSX_BUNDLE_INFO_PLIST "${CMAKE_CURRENT_LIST_DIR}/Info.plist.in"
        MACOSX_BUNDLE_GUI_IDENTIFIER "app.umbra.black-hole-sim"
        MACOSX_BUNDLE_BUNDLE_NAME Umbra
        MACOSX_BUNDLE_BUNDLE_VERSION "${PROJECT_VERSION}"
        MACOSX_BUNDLE_SHORT_VERSION_STRING "${PROJECT_VERSION}"
    )
    if(EXISTS "${_umbra_icon}")
        set(_icns "${CMAKE_CURRENT_BINARY_DIR}/Umbra.icns")
        add_custom_command(OUTPUT "${_icns}"
            COMMAND /bin/sh "${PROJECT_SOURCE_DIR}/scripts/macos-icon.sh" "${_umbra_icon}" "${_icns}"
            DEPENDS "${_umbra_icon}" "${PROJECT_SOURCE_DIR}/scripts/macos-icon.sh"
            VERBATIM)
        set_source_files_properties("${_icns}" PROPERTIES MACOSX_PACKAGE_LOCATION Resources)
        target_sources(umbra PRIVATE "${_icns}")
        set_target_properties(umbra PROPERTIES MACOSX_BUNDLE_ICON_FILE Umbra.icns)
    endif()
    install(TARGETS umbra BUNDLE DESTINATION .)
else()
    if(WIN32)
        set_target_properties(umbra PROPERTIES WIN32_EXECUTABLE TRUE)
        if(MSVC)
            # Keep private build paths out of a distributed PE's CodeView record.
            target_link_options(umbra PRIVATE /PDBALTPATH:%_PDB%)
        endif()
        if(CMAKE_HOST_WIN32 AND EXISTS "${_umbra_icon}")
            enable_language(RC)
            find_program(UMBRA_POWERSHELL NAMES pwsh powershell REQUIRED)
            set(_ico "${CMAKE_CURRENT_BINARY_DIR}/Umbra.ico")
            add_custom_command(OUTPUT "${_ico}"
                COMMAND "${UMBRA_POWERSHELL}" -NoProfile -NonInteractive -File
                        "${PROJECT_SOURCE_DIR}/scripts/windows-icon.ps1" "${_umbra_icon}" "${_ico}"
                DEPENDS "${_umbra_icon}" "${PROJECT_SOURCE_DIR}/scripts/windows-icon.ps1"
                VERBATIM)
            file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/Umbra.rc" "1 ICON \"${_ico}\"\n")
            add_custom_target(umbra_icon DEPENDS "${_ico}")
            add_dependencies(umbra umbra_icon)
            target_sources(umbra PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/Umbra.rc")
        endif()
    endif()
    install(TARGETS umbra RUNTIME DESTINATION .)
endif()

# An explicit asset selection also keeps captures, local settings, and temporary
# project files out of the installer.
function(umbra_resource filename folder)
    if(APPLE)
        set_source_files_properties("${filename}" PROPERTIES
            MACOSX_PACKAGE_LOCATION "Resources/${folder}")
        target_sources(umbra PRIVATE "${filename}")
    else()
        install(FILES "${filename}" DESTINATION "${folder}")
    endif()
endfunction()

file(GLOB _umbra_resources RELATIVE "${PROJECT_SOURCE_DIR}" CONFIGURE_DEPENDS
    shaders/*.vert shaders/*.frag shaders/*.glsl assets/fonts/*.ttf assets/fonts/*.otf
    assets/fonts/*LICENSE* assets/sky/gaia_?.rgb9e5 assets/sky/hiptyc.bin assets/sky/checksums.sha256
    assets/sky/README.md assets/umbra.png docs/*.md screenshots/*.jpg
    scripts/README.md README.md LICENSE LICENSE.md)
foreach(_resource IN LISTS _umbra_resources)
    get_filename_component(_folder "${_resource}" DIRECTORY)
    if(NOT _folder)
        set(_folder .)
    endif()
    umbra_resource("${PROJECT_SOURCE_DIR}/${_resource}" "${_folder}")
endforeach()

# vcpkg's installed notices include the exact dependency versions and their
# bundled third-party code. Keep each file in a separate named directory.
if(DEFINED VCPKG_INSTALLED_DIR AND DEFINED VCPKG_TARGET_TRIPLET)
    foreach(_lib IN ITEMS sdl3 freetype libpng zlib brotli bzip2)
        set(_license "${VCPKG_INSTALLED_DIR}/${VCPKG_TARGET_TRIPLET}/share/${_lib}/copyright")
        if(EXISTS "${_license}")
            umbra_resource("${_license}" "licenses/${_lib}")
        endif()
    endforeach()
endif()
umbra_resource("${CMAKE_CURRENT_LIST_DIR}/ThirdParty.txt" licenses)
if(UNIX AND NOT APPLE)
    install(PROGRAMS "${PROJECT_SOURCE_DIR}/scripts/install-menu.sh" DESTINATION .)
    install(FILES "${PROJECT_SOURCE_DIR}/assets/umbra.svg" DESTINATION assets)
endif()
