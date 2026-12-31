# Building portable desktop packages

The [manual desktop workflow](../.github/workflows/desktop.yml) builds Windows x64, Apple silicon and Intel Mac packages. Each job compiles the C++ tests, checks the packaged sky and licenses, then runs the installed app from a separate directory with `--portable --validate --test-controls --size 640x360 --capture …`. The [verification script](../cmake/Verify.cmake) checks the generated PNG header and size. The workflow retains each image separately from the application archive. A successful check exercises the driver available to the runner. It cannot predict the frame rate on other hardware.

The release builds link SDL 3, FreeType, libpng and zlib statically. The app needs the computer's own [OpenGL 4.1](https://developer.apple.com/documentation/appkit/opengl-profiles) driver. Windows CI uses a checksum-pinned [Mesa](https://github.com/pal1000/mesa-dist-win) software driver only in a disposable test copy. The CUDA build targets NVIDIA on Linux.

## Local prerequisites

Use CMake 3.25 or newer, Git and a C++17 compiler. The following commands assume a clone of [vcpkg](https://github.com/microsoft/vcpkg/tree/2026.10.16) at the pinned release outside the project. Run from the simulator project root. Set `VCPKG_ROOT` to that vcpkg checkout.

### Windows x64

Install Visual Studio 2022 or newer with Desktop development with C++, a Windows SDK and PowerShell. The [static Windows triplet](https://learn.microsoft.com/en-us/vcpkg/users/platforms/windows) requires the matching static MSVC runtime.

```powershell
& "$env:VCPKG_ROOT/bootstrap-vcpkg.bat" -disableMetrics
& "$env:VCPKG_ROOT/vcpkg.exe" install sdl3 'freetype[core,zlib]' libpng --triplet x64-windows-static
cmake -S . -B build-windows -A x64 -DUMBRA_CUDA=OFF `
    "-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" `
    "-DVCPKG_INSTALLED_DIR=$env:VCPKG_ROOT/installed" `
    -DVCPKG_TARGET_TRIPLET=x64-windows-static -DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreaded
cmake --build build-windows --config Release --parallel
ctest --test-dir build-windows -C Release --output-on-failure
cmake --install build-windows --config Release --prefix build-windows/Umbra
```

Launch `build-windows/Umbra/umbra.exe` and keep the resource folders next to it.

### macOS

Install Apple's developer command-line tools. The workflow targets macOS 13 or later. Apple has deprecated OpenGL, so a working 4.1 core profile is required. Build for the architecture of the current machine.

```sh
export MACOSX_DEPLOYMENT_TARGET=13.0
case "$(uname -m)" in
    arm64) triplet=arm64-osx ;;
    x86_64) triplet=x64-osx ;;
esac
"$VCPKG_ROOT/bootstrap-vcpkg.sh" -disableMetrics
"$VCPKG_ROOT/vcpkg" install sdl3 'freetype[core,zlib]' libpng --triplet "$triplet"
cmake -S . -B build-mac -DCMAKE_BUILD_TYPE=Release -DUMBRA_CUDA=OFF \
    "-DCMAKE_TOOLCHAIN_FILE=$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" \
    "-DVCPKG_INSTALLED_DIR=$VCPKG_ROOT/installed" "-DVCPKG_TARGET_TRIPLET=$triplet"
cmake --build build-mac --parallel
ctest --test-dir build-mac --output-on-failure
cmake --install build-mac --prefix build-mac/package
codesign --force --sign - --timestamp=none build-mac/package/Umbra.app
codesign --verify --strict build-mac/package/Umbra.app
```

Open `build-mac/package/Umbra.app` from Finder. The [bundle](../cmake/Install.cmake) stores resources under `Contents/Resources`, which is [SDL's default data directory](https://wiki.libsdl.org/SDL3/SDL_GetBasePath) on macOS. The workflow uses an ad hoc signature for bundle integrity. The downloaded Mac application has no Developer ID signature or Apple notarization. A local build is available when organizational policy restricts downloaded applications.
