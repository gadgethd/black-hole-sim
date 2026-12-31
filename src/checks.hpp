#pragma once
#include "app.hpp"
namespace umbra {
void validate(App& app);
void validate4K(App& app);
void benchmark(App& app,int frames,const Str& name,bool present,const fs::path& output);
void verifyControls(App& app);
}
