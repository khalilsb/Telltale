#pragma once
// The parts of a case that aero-wing and aero-aircraft read in the same way.
#include "aero/wing.hpp"
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <stdexcept>
#include <string>
#include <string_view>

using nlohmann::json;

inline aero::Wing read_wing(const json& j) {
    aero::Wing wing;
    auto mean_line = [](const json& c) { return aero::MeanLine{c.at("maximum").get<double>(), c.value("position", 0.4)}; };
    for (const auto& s : j.at("sections")) {
        wing.sections.push_back({s.at("y").get<double>(), s.value("x_leading", 0.), s.value("z", 0.),
                                 s.at("chord").get<double>(), s.value("twist", 0.)});
        if (s.contains("camber")) wing.sections.back().mean_line = mean_line(s["camber"]);
        if (s.contains("thickness")) wing.sections.back().thickness = s["thickness"].get<double>();
    }
    if (j.contains("camber")) {
        const auto line = mean_line(j["camber"]);
        wing.camber = line.camber;
        wing.camber_position = line.position;
    }
    if (j.contains("thickness") && !(j["thickness"].get<double>() > 0 && j["thickness"].get<double>() <= 0.4))
        throw std::invalid_argument("thickness must be above 0 and at most 0.4 chords");
    // A section without its own thickness has the wing's, if any section has one.
    if (std::any_of(wing.sections.begin(), wing.sections.end(), [](const auto& s) { return s.thickness.has_value(); }))
        for (auto& s : wing.sections) {
            if (s.thickness) continue;
            if (!j.contains("thickness")) throw std::invalid_argument("give every section a thickness, or the wing one for the others");
            s.thickness = j["thickness"].get<double>();
        }
    return wing;
}

inline aero::LatticeSettings read_lattice(const json& j) {
    aero::LatticeSettings settings;
    if (!j.contains("lattice")) return settings;
    const auto& l = j["lattice"];
    auto count = [&l](const char* key, int fallback) {
        if (!l.contains(key)) return fallback;
        // Read as a double so that 40.0 is accepted and 2^32+8 is not wrapped to 8.
        const double v = l[key].is_number() ? l[key].get<double>() : -1;
        if (!(v >= 0 && v <= 8192 && v == std::floor(v)))
            throw std::invalid_argument(std::string("lattice.") + key + " must be a whole number, at most 8192");
        return static_cast<int>(v);
    };
    settings.chordwise = count("chordwise", settings.chordwise);
    settings.spanwise = count("spanwise", settings.spanwise);
    const std::string spacing = l.value("spacing", std::string("cosine"));
    if (spacing == "sections") settings.spacing = aero::SpanSpacing::sections;
    else if (spacing != "cosine") throw std::invalid_argument("lattice.spacing must be cosine or sections");
    return settings;
}

// A misspelled optional key would otherwise run a different case without a word.
inline void only_keys(const json& j, const std::string& where, std::initializer_list<std::string_view> known) {
    if (!j.is_object()) throw std::invalid_argument(where + " must be an object");
    for (const auto& item : j.items())
        if (std::find(known.begin(), known.end(), item.key()) == known.end())
            throw std::invalid_argument(where + " has no field \"" + item.key() + "\"");
}

inline json forces(const aero::WingForces& f) { return {{"lift", f.lift}, {"drag", f.drag}, {"side", f.side}}; }
