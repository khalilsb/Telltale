// aero-aircraft: several lifting surfaces that feel each other. Reads a case (see
// schemas/aircraft.schema.json) and writes the loads at each incidence as JSON.
#include "aero/aircraft.hpp"
#include "wing_case.hpp"
#include <fstream>
#include <iostream>
#include <set>

namespace {
const json& list(const json& j, const char* key, const std::string& where) {
    if (!j.at(key).is_array()) throw std::invalid_argument(where+": "+key+" must be a list");
    return j[key];
}

// A longer list would otherwise be cut to its first three numbers without a word.
aero::Vec3 point(const json& j, const char* key) {
    if (!j.contains(key)) return {};
    if (!j[key].is_array() || j[key].size() != 3) throw std::invalid_argument(std::string(key)+" needs three numbers");
    return j[key].get<aero::Vec3>();
}

aero::Surface read_surface(const json& j) {
    const std::string name = j.at("name").get<std::string>(), where = "surface \""+name+"\"";
    if (name.empty()) throw std::invalid_argument("a surface needs a name");
    only_keys(j, where, {"name", "sections", "camber", "lattice", "position", "setting", "vertical", "joined_to", "circulation"});
    for (const auto& s : list(j, "sections", where)) {
        only_keys(s, where+": a section", {"y", "x_leading", "z", "chord", "twist", "camber"});
        if (s.contains("camber")) only_keys(s["camber"], where+": the camber of a section", {"maximum", "position"});
    }
    if (j.contains("camber")) only_keys(j["camber"], where+": camber", {"maximum", "position"});
    if (j.contains("lattice")) only_keys(j["lattice"], where+": lattice", {"chordwise", "spanwise", "spacing"});
    aero::Surface out;
    out.name = name;
    try {
        out.wing = read_wing(j);
        out.lattice = read_lattice(j);
    } catch (const std::invalid_argument& e) { throw std::invalid_argument(where+": "+e.what()); }
    out.position = point(j, "position");
    out.setting = j.value("setting", 0.);
    out.vertical = j.value("vertical", false);
    out.joined_to = j.value("joined_to", std::string());
    if (j.contains("joined_to") && out.joined_to.empty()) throw std::invalid_argument(where+": joined_to needs the name of a surface");
    return out;
}

json run(const json& j) {
    only_keys(j, "the case", {"surfaces", "alpha", "beta", "reference", "moment_reference", "derivatives", "trim"});
    std::vector<aero::Surface> given;
    std::set<std::string> names;
    for (const auto& s : list(j, "surfaces", "the case")) {
        given.push_back(read_surface(s));
        if (!names.insert(given.back().name).second) throw std::invalid_argument("two surfaces are called \""+given.back().name+"\"");
    }
    const auto surfaces = aero::place(given);
    std::vector<double> prescribed;
    std::size_t with_circulation = 0;
    for (std::size_t k = 0; k < surfaces.size(); ++k) {
        const auto& s = j["surfaces"][k];
        if (!s.contains("circulation")) continue;
        const auto gamma = s["circulation"].get<std::vector<double>>();
        if (gamma.size() != surfaces[k].lattice.panels.size())
            throw std::invalid_argument("surface \""+surfaces[k].name+"\": circulation needs one value per panel, "+std::to_string(surfaces[k].lattice.panels.size()));
        prescribed.insert(prescribed.end(), gamma.begin(), gamma.end());
        ++with_circulation;
    }
    if (with_circulation != 0 && with_circulation != surfaces.size())
        throw std::invalid_argument("give every surface a circulation, or none");
    if (surfaces.empty()) throw std::invalid_argument("an aircraft needs at least one surface");
    const auto& main = surfaces[0].lattice;
    aero::AircraftReference reference{main.area, main.mean_chord, main.span};
    if (j.contains("reference")) {
        const auto& r = j["reference"];
        only_keys(r, "reference", {"area", "chord", "span"});
        reference = {r.at("area").get<double>(), r.at("chord").get<double>(), r.at("span").get<double>()};
    }
    reference.point = point(j, "moment_reference");
    std::vector<double> alphas;
    if (j.at("alpha").is_array()) alphas = j["alpha"].get<std::vector<double>>();
    else alphas.push_back(j["alpha"].get<double>());
    if (alphas.empty()) throw std::invalid_argument("alpha needs at least one value");
    if (!prescribed.empty() && alphas.size() != 1) throw std::invalid_argument("a prescribed circulation needs a single alpha");
    const double beta = j.value("beta", 0.);
    const bool derivatives = j.value("derivatives", false);
    if (!prescribed.empty() && (derivatives || j.contains("trim")))
        throw std::invalid_argument("derivatives and trim solve for the circulation, so it cannot be prescribed");

    auto loads = [&](const aero::AircraftSolution& s) {
        json each = json::array();
        for (std::size_t k = 0; k < surfaces.size(); ++k) {
            const auto& one = s.surfaces[k];
            json strips = json::array();
            for (const auto& strip : one.strips)
                strips.push_back({{"at", strip.at}, {"chord", strip.chord}, {"circulation", strip.circulation}});
            each.push_back({{"name", surfaces[k].name}, {"near_field", forces(one.force)}, {"moment", one.moment}, {"strips", strips}});
        }
        return json{{"alpha", s.alpha}, {"beta", s.beta}, {"near_field", forces(s.near_field)},
                    {"far_field", forces(s.far_field)}, {"moment", s.moment}, {"surfaces", each}};
    };
    json points = json::array();
    for (const double alpha : alphas) {
        points.push_back(loads(aero::solve_aircraft(surfaces, alpha, beta, reference, prescribed)));
        if (!derivatives) continue;
        const auto s = aero::stability(given, alpha, beta, reference);
        auto slopes = [](const aero::LoadSlope& d) {
            return json{{"near_field", forces(d.near_field)}, {"far_field", forces(d.far_field)}, {"moment", d.moment}};
        };
        json setting = json::object();
        for (std::size_t k = 0; k < given.size(); ++k)
            if (s.setting[k]) setting[given[k].name] = slopes(*s.setting[k]);
        points.back()["derivatives"] = {{"alpha", slopes(s.alpha)}, {"beta", slopes(s.beta)}, {"setting", setting}};
        points.back()["neutral_point"] = nullptr;
        if (s.neutral_x)
            points.back()["neutral_point"] = {{"x", *s.neutral_x}, {"behind_reference", (*s.neutral_x-reference.point[0])/reference.chord}};
    }
    json trimmed;
    if (j.contains("trim")) {
        const auto& t = j["trim"];
        only_keys(t, "trim", {"surface", "lift"});
        const std::string name = t.at("surface").get<std::string>();
        const auto at = std::find_if(given.begin(), given.end(), [&](const auto& s) { return s.name == name; });
        if (at == given.end()) throw std::invalid_argument("trim: there is no surface called \""+name+"\"");
        const auto found = aero::trim(given, at-given.begin(), t.at("lift").get<double>(), beta, reference);
        trimmed = {{"surface", name}, {"setting", found.setting}, {"passes", found.passes}, {"point", loads(found.solution)}};
    }
    json geometry = json::array();
    for (const auto& s : surfaces)
        geometry.push_back({{"name", s.name}, {"span", s.lattice.span}, {"area", s.lattice.area}, {"mean_chord", s.lattice.mean_chord},
                            {"chordwise", s.lattice.rows}, {"spanwise", s.lattice.strips}});
    json out{{"schema_version", "1.0"},
            {"reference", {{"area", reference.area}, {"chord", reference.chord}, {"span", reference.span}, {"point", reference.point}}},
            {"geometry", geometry}, {"points", points}};
    if (!trimmed.is_null()) out["trim"] = trimmed;
    return out;
}
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 5 || std::string_view(argv[1]) != "--case" || std::string_view(argv[3]) != "--out")
        throw std::invalid_argument("usage: aero-aircraft --case aircraft.json --out result.json (- for standard output)");
    std::ifstream input(argv[2]);
    if (!input) throw std::invalid_argument(std::string("cannot read ")+argv[2]);
    const json result = run(json::parse(input));
    if (std::string_view(argv[4]) == "-") {
        std::cout << result.dump() << '\n';
    } else {
        std::ofstream out(argv[4]);
        if (!out) throw std::invalid_argument(std::string("cannot write ")+argv[4]);
        out << result.dump(1) << '\n';
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << "aero-aircraft: " << e.what() << '\n';
    return 1;
}
