// Tab-separated project format. Doubles round-trip exactly, so a loaded part rebuilds identically.
// A bad file is rejected as a whole and never replaces the part that is open.
#include "model.h"
#include "shading.h"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>
#include <type_traits>

namespace anvil {
namespace {

const char* kindName(Kind k) {
    switch (k) {
    case Kind::Plane: return "plane";
    case Kind::Sweep: return "sweep";
    case Kind::Loft: return "loft";
    case Kind::Mirror: return "mirror";
    case Kind::LinearPattern: return "linearpattern";
    case Kind::CircularPattern: return "circularpattern";
    case Kind::Fillet: return "fillet";
    case Kind::Chamfer: return "chamfer";
    case Kind::Extrude: return "extrude";
    case Kind::Axis: return "axis";
    case Kind::Point: return "point";
    case Kind::Draft: return "draft";
    case Kind::Thicken: return "thicken";
    case Kind::Knit: return "knit";
    case Kind::OffsetSurface: return "offsetsurface";
    case Kind::Boolean: return "boolean";
    case Kind::DeleteBody: return "deletebody";
    case Kind::DeleteFace: return "deleteface";
    case Kind::SplitLine: return "splitline";
    case Kind::Shell: return "shell";
    case Kind::Component: return "component";
    case Kind::Mate: return "mate";
    case Kind::CurvePattern: return "curvepattern";
    case Kind::SketchPattern: return "sketchpattern";
    case Kind::FillPattern: return "fillpattern";
    case Kind::VariablePattern: return "variablepattern";
    case Kind::TablePattern: return "tablepattern";
    case Kind::InsertPart: return "insertpart";
    case Kind::MoveCopy: return "movecopy";
    case Kind::ProjectCurve: return "projectcurve";
    case Kind::PlanarSurface: return "planarsurface";
    case Kind::FillSurface: return "fillsurface";
    case Kind::BlendSurface: return "blendsurface";
    case Kind::Measure: return "measure";
    default: return "revolve";
    }
}
bool kindFrom(const std::string& s, Kind& k) {
    for (Kind c : {Kind::Fillet, Kind::Chamfer, Kind::Extrude, Kind::Revolve, Kind::Plane, Kind::Sweep, Kind::Loft, Kind::Mirror, Kind::LinearPattern, Kind::CircularPattern, Kind::Axis, Kind::Draft,
                   Kind::Thicken, Kind::Knit, Kind::OffsetSurface, Kind::Boolean, Kind::DeleteBody, Kind::DeleteFace, Kind::SplitLine, Kind::Shell, Kind::Component, Kind::Mate,
                   Kind::CurvePattern, Kind::SketchPattern, Kind::FillPattern, Kind::VariablePattern, Kind::TablePattern, Kind::InsertPart, Kind::MoveCopy, Kind::ProjectCurve, Kind::PlanarSurface, Kind::Point, Kind::FillSurface, Kind::BlendSurface, Kind::Measure})
        if (s == kindName(c)) { k = c; return true; }
    return false;
}
const char* opName(Op o) { return o == Op::Base ? "base" : o == Op::Union ? "union" : o == Op::Cut ? "subtract" : o == Op::NewBody ? "newbody" : o == Op::Exclude ? "exclude" : "intersect"; }
bool opFrom(const std::string& s, Op& o) {
    for (Op c : {Op::Base, Op::Union, Op::Cut, Op::Intersect, Op::NewBody, Op::Exclude})
        if (s == opName(c)) { o = c; return true; }
    return false;
}
// The shortest text that reads back as exactly this double (to_chars guarantees it): short in the file, and several
// times faster than %.17g, which counts since the part is written out every frame for undo.
std::string num(double v) { char b[32]; const auto r = std::to_chars(b, b + sizeof(b), v); return std::string(b, r.ptr); }
// Text that can't break a line or a sketch pattern's row= list: % | : tab and line ends as %XX.
std::string escapeCell(const std::string& text) {
    std::string out;
    for (char ch : text) out += ch == '%' ? "%25" : ch == '|' ? "%7C" : ch == ':' ? "%3A" : ch == '\t' ? "%09" : ch == '\n' ? "%0A" : ch == '\r' ? "%0D" : std::string(1, ch);
    return out;
}
std::string unescapeCell(const std::string& text) {
    std::string out;
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '%' && i + 2 < text.size()) { out += (char)std::strtol(text.substr(i + 1, 2).c_str(), nullptr, 16); i += 2; }
        else out += text[i];
    }
    return out;
}
// A sketch pattern row: its cells as value, or value:expression, joined by |.
std::string rowText(const std::vector<TableCell>& row) {
    std::string out;
    for (size_t k = 0; k < row.size(); ++k) out += (k ? "|" : "") + num(row[k].value) + (row[k].expr.empty() ? std::string() : ":" + escapeCell(row[k].expr));
    return out;
}

// What serializeProject writes into: a plain string, several times quicker than an ostringstream for many small pieces,
// which counts since the part is written out every frame for undo. Each type comes out as the stream wrote it: a bare
// double as its default %g (those that must read back exactly go through num), chars as characters, integers in decimal.
struct TextOut {
    std::string s;
    TextOut& operator<<(const std::string& v) { s += v; return *this; }
    TextOut& operator<<(const char* v) { s += v; return *this; }
    TextOut& operator<<(char v) { s += v; return *this; }
    TextOut& operator<<(signed char v) { s += (char)v; return *this; }
    TextOut& operator<<(unsigned char v) { s += (char)v; return *this; }
    TextOut& operator<<(bool v) { s += v ? '1' : '0'; return *this; }
    TextOut& operator<<(double v) { char b[32]; std::snprintf(b, sizeof b, "%g", v); s += b; return *this; }
    TextOut& operator<<(float v) { return *this << (double)v; }
    template <class T, std::enable_if_t<std::is_integral_v<T>, int> = 0> TextOut& operator<<(T v) {
        char b[24];
        const auto r = std::to_chars(b, b + sizeof b, v);
        s.append(b, r.ptr);
        return *this;
    }
};
std::vector<std::string> splitTabs(const std::string& line) {
    std::vector<std::string> out;
    size_t a = 0;
    for (;;) {
        size_t b = line.find('\t', a);
        out.push_back(line.substr(a, b == std::string::npos ? b : b - a));
        if (b == std::string::npos) return out;
        a = b + 1;
    }
}
bool toD(const std::string& s, double& v) {
    if (s.empty()) return false;
    char* end = nullptr;
    v = std::strtod(s.c_str(), &end);
    return end && *end == 0 && v == v;
}
bool toI(const std::string& s, int& v) {
    double d;
    if (!toD(s, d) || d != (int)d) return false;
    v = (int)d;
    return true;
}
} // namespace

const Material& defaultMaterial() {
    // No material at all, in no list: the user's own values (Dec 2026). Never edited; a part's first material starts from it. Exports still name its slot
    // Default: Unreal reads the name None as no name.
    static const Material m = [] {
        Material d;
        d.name = "Default";
        for (int k = 0; k < 3; ++k) d.color[k] = kDefaultMaterialColor[k];
        d.metallic = 0; d.roughness = 0.117; d.specular = 1; d.transparency = 0; d.ior = 1;
        return d;
    }();
    return m;
}
const std::vector<Material>& materialLibrary() {
    // Base colors are the usual measured ones for metals; the rest are starting points.
    static const std::vector<Material> library = [] {
        auto make = [](const char* name, double r, double g, double b, double metallic, double roughness, double specular, double transparency, double ior, double grain = 0) {
            Material m; m.name = name; m.color[0] = r; m.color[1] = g; m.color[2] = b;
            m.metallic = metallic; m.roughness = roughness; m.specular = specular; m.transparency = transparency; m.ior = ior; m.grain = grain;
            return m;
        };
        return std::vector<Material>{
            make("Copper", 0.955, 0.638, 0.538, 1, 0.3, 0.5, 0, 1.5),
            make("Steel", 0.56, 0.57, 0.58, 1, 0.4, 0.5, 0, 1.5),
            make("Aluminium", 0.913, 0.922, 0.924, 1, 0.35, 0.5, 0, 1.5),
            make("Inox", 0.7, 0.71, 0.72, 1, 0.2, 0.5, 0, 1.5),
            make("Satin steel", 0.6, 0.61, 0.62, 1, 0.3, 0.5, 0, 1.5, 0.5), // sandblasted: a fine grain over soft reflections
            make("Glass", 1, 1, 1, 0, 0, 0.5, 1, 1.5),
            make("Frosted glass", 1, 1, 1, 0, 0.45, 0.5, 1, 1.5),
            make("Rubber", 0.05, 0.05, 0.05, 0, 0.9, 0.3, 0, 1.5),
            make("Paint", 0.8, 0.2, 0.1, 0, 0.4, 0.5, 0, 1.5),
            [&] { // nodes: paint chipped on outside edges, rust, grime (shaderWornPaintGraph); plain values are its paint
                Material m = make("Worn painted metal", 0.33, 0.42, 0.36, 0, 0.5, 0.5, 0, 1.5);
                m.graph = shaderWornPaintGraph();
                return m;
            }(),
            [&] { // nodes: zinc spangles (shaderGalvanizedGraph); plain values are its average
                Material m = make("Galvanized steel", 0.68, 0.69, 0.72, 1, 0.26, 0.5, 0, 1.5);
                m.graph = shaderGalvanizedGraph();
                return m;
            }(),
            [&] { // nodes: pores, spalls, cracks, water streaks (shaderConcreteGraph); plain values are its average
                Material m = make("Concrete", 0.61, 0.6, 0.57, 0, 0.85, 0.5, 0, 1.5);
                m.graph = shaderConcreteGraph();
                return m;
            }(),
            // Nodes too (weathered.cpp); plain values are their averages.
            [&] { Material m = make("Rusted steel", 0.42, 0.22, 0.12, 0, 0.88, 0.35, 0, 1.5); m.graph = shaderRustGraph(); return m; }(),
            [&] { Material m = make("Leaking rust", 0.68, 0.58, 0.45, 0, 0.6, 0.5, 0, 1.5); m.graph = shaderRustLeaksGraph(); return m; }(),
            [&] { Material m = make("Scratched metal", 0.6, 0.6, 0.61, 1, 0.38, 0.5, 0, 1.5); m.graph = shaderScratchedMetalGraph(); return m; }(),
            [&] { Material m = make("Scratched paint", 0.7, 0.47, 0.17, 0, 0.45, 0.5, 0, 1.5); m.graph = shaderScratchedPaintGraph(); return m; }(),
            [&] { Material m = make("Weathered wood", 0.45, 0.35, 0.27, 0, 0.85, 0.35, 0, 1.5); m.graph = shaderWeatheredWoodGraph(); return m; }(),
            [&] { Material m = make("Peeling painted wood", 0.35, 0.5, 0.5, 0, 0.7, 0.4, 0, 1.5); m.graph = shaderPaintedWoodGraph(); return m; }(),
        };
    }();
    return library;
}

namespace {
Configuration* findConfig(Part& part, const std::string& name) {
    for (Configuration& c : part.configs) if (c.name == name) return &c;
    return nullptr;
}
} // namespace

Configuration captureConfiguration(const Part& part, const std::string& name) {
    Configuration c;
    c.name = name;
    for (const Configuration& k : part.configs) if (k.name == name) c.label = k.label;
    for (const Variable& v : part.variables) if (!v.config.empty() && v.config == name) c.vars.push_back(v);
    for (const Feature& f : part.features) if (f.suppressed) c.suppressed.push_back(f.id);
    return c;
}

bool switchConfiguration(Part& part, const std::string& name) {
    Configuration* to = findConfig(part, name);
    if (!to) return false;
    if (Configuration* from = findConfig(part, part.activeConfig)) *from = captureConfiguration(part, from->name);
    // The old one's own variables leave, the new one's come in; the globals stay where they are.
    part.variables.erase(std::remove_if(part.variables.begin(), part.variables.end(), [&](const Variable& v) { return !v.config.empty(); }), part.variables.end());
    to = findConfig(part, name);
    for (Variable v : to->vars) { v.config = name; part.variables.push_back(v); }
    to->vars.clear(); // live now
    for (Feature& f : part.features) f.suppressed = std::find(to->suppressed.begin(), to->suppressed.end(), f.id) != to->suppressed.end();
    part.activeConfig = name;
    return true;
}

std::string addConfiguration(Part& part, const std::string& wanted) {
    if (part.configs.empty()) { part.configs.push_back(captureConfiguration(part, "Default")); part.activeConfig = "Default"; }
    std::string base = wanted.empty() ? "Configuration" : wanted, name = base;
    for (int k = 2; findConfig(part, name); ++k) name = base + " " + std::to_string(k);
    // The live state is kept as the active one, and copied: its own variables become the new one's.
    if (Configuration* from = findConfig(part, part.activeConfig)) *from = captureConfiguration(part, from->name);
    Configuration made = captureConfiguration(part, part.activeConfig);
    made.name = name;
    made.label.clear();
    for (Variable& v : made.vars) v.config = name;
    part.variables.erase(std::remove_if(part.variables.begin(), part.variables.end(), [&](const Variable& v) { return !v.config.empty(); }), part.variables.end());
    for (const Variable& v : made.vars) part.variables.push_back(v);
    made.vars.clear(); // live now
    part.configs.push_back(made);
    part.activeConfig = name;
    return name;
}

bool renameConfiguration(Part& part, const std::string& from, const std::string& to) {
    if (to.empty() || to.find('\t') != std::string::npos || findConfig(part, to)) return false;
    Configuration* c = findConfig(part, from);
    if (!c) return false;
    c->name = to;
    for (Variable& v : c->vars) v.config = to;
    for (Variable& v : part.variables) if (v.config == from) v.config = to;
    if (part.activeConfig == from) part.activeConfig = to;
    return true;
}

bool deleteConfiguration(Part& part, const std::string& name) {
    if (!findConfig(part, name) || part.configs.size() < 2) return false;
    if (part.activeConfig == name)
        for (const Configuration& c : part.configs) if (c.name != name) { switchConfiguration(part, c.name); break; }
    part.configs.erase(std::remove_if(part.configs.begin(), part.configs.end(), [&](const Configuration& c) { return c.name == name; }), part.configs.end());
    if (part.configs.size() == 1) { // the part's plain state again: what was that configuration's is everyone's
        for (Variable& v : part.variables) v.config.clear();
        part.configs.clear();
        part.activeConfig.clear();
    }
    return true;
}

std::vector<Variable> configVariables(const Part& part) {
    std::vector<Variable> out;
    for (const Configuration& c : part.configs) {
        if (c.name == part.activeConfig) { for (const Variable& v : part.variables) if (v.config == c.name) out.push_back(v); }
        else for (Variable v : c.vars) { v.config = c.name; out.push_back(v); }
    }
    return out;
}

bool variableNameFree(const Part& part, const std::string& name, const std::string& config) {
    for (const Variable& v : part.variables) if (v.name == name && (v.config.empty() || v.config == config || config.empty())) return false;
    for (const Configuration& c : part.configs)
        for (const Variable& v : c.vars) if (v.name == name && (config.empty() || c.name == config)) return false;
    return true;
}

bool addVariableGroup(Part& part, const std::string& collection, const std::string& name) {
    if (name.empty() || name.find('\t') != std::string::npos) return false;
    for (const Part::VarGroup& g : part.varGroups) if (g.collection == collection && g.name == name) return false;
    part.varGroups.push_back({collection, name});
    return true;
}

std::string serializeMaterial(const Material& m) {
    TextOut o;
    o << "material\t" << m.name << "\t" << num(m.color[0]) << "\t" << num(m.color[1]) << "\t" << num(m.color[2]) << "\t" << num(m.metallic) << "\t" << num(m.roughness)
      << "\t" << num(m.specular) << "\t" << num(m.transparency) << "\t" << num(m.ior) << (m.grain != 0 ? "\t" + num(m.grain) : std::string()) << "\n";
    if (m.preview != 1) o << "mpreview\t" << m.preview << "\n";
    // Its nodes, when it uses them: the lines after a material are its graph's.
    if (!m.graph.empty()) {
        o << "mgraph\t" << m.graph.nextId << "\n";
        for (const ShaderNode& sn : m.graph.nodes) {
            o << "mnode\t" << sn.id << "\t" << sn.type << "\t" << num(sn.x) << "\t" << num(sn.y) << "\t" << sn.option << "\n";
            for (const auto& [input, v] : sn.values) o << "mvalue\t" << sn.id << "\t" << input << "\t" << num(v[0]) << "\t" << num(v[1]) << "\t" << num(v[2]) << "\n";
            for (const auto& [input, e] : sn.exprs) if (!e.empty()) o << "mexpr\t" << sn.id << "\t" << input << "\t" << e << "\n";
            if (!sn.name.empty()) o << "mname\t" << sn.id << "\t" << sn.name << "\n";
            if (!sn.file.empty()) o << "mfile\t" << sn.id << "\t" << sn.file << "\n";
            for (const auto& s : sn.stops) o << "mstop\t" << sn.id << "\t" << num(s[0]) << "\t" << num(s[1]) << "\t" << num(s[2]) << "\t" << num(s[3]) << "\n";
        }
        for (const ShaderLink& l : m.graph.links) {
            o << "mlink\t" << l.from << "\t" << l.fromSocket << "\t" << l.to << "\t" << l.toSocket;
            if (l.place) o << "\t" << l.place;
            o << "\n";
        }
        for (const ShaderPin& pin : m.graph.pins) o << "mpin\t" << pin.node << "\t" << (pin.input.empty() ? "*" : pin.input) << "\n"; // *: the whole node
        auto oneLine = [](const std::string& s) { // a frame's words: typed freely, so a line break is written \n and a backslash doubled
            std::string r;
            for (char c : s) { if (c == '\n') r += "\\n"; else if (c == '\\') r += "\\\\"; else r += c == '\t' || c == '\r' ? ' ' : c; }
            return r;
        };
        for (const ShaderFrame& f : m.graph.frames)
            o << "mframe\t" << f.id << "\t" << num(f.x) << "\t" << num(f.y) << "\t" << num(f.w) << "\t" << num(f.h) << "\t" << (int)f.color << "\t" << oneLine(f.title) << "\t" << oneLine(f.text) << "\n";
    }
    return o.s;
}
bool parseMaterial(const std::string& text, Material& out, std::string* error) {
    Part p;
    std::string why;
    if (!parseProject(text, p, &why)) { if (error) *error = why; return false; }
    if (p.materials.size() != 1) { if (error) *error = p.materials.empty() ? "no material in it." : "more than one material in it."; return false; }
    out = p.materials[0];
    return true;
}
namespace {
// A material's name as a file name: what Windows refuses in one becomes "_".
std::string materialFileName(const std::string& name) {
    std::string s = name;
    for (char& ch : s) if (std::strchr("<>:\"/\\|?*", ch) || (unsigned char)ch < 32) ch = '_';
    while (!s.empty() && (s.back() == '.' || s.back() == ' ')) s.pop_back();
    return (s.empty() ? std::string("Material") : s) + ".xmat";
}
} // namespace
bool saveLibraryMaterial(const std::string& folder, const Material& m, bool* replaced, std::string* why) {
    std::error_code e;
    std::filesystem::create_directories(folder, e);
    const std::filesystem::path path = std::filesystem::path(folder) / materialFileName(m.name);
    const std::filesystem::path older = std::filesystem::path(path).replace_extension(".anvmat"); // the same material, saved before the app was called Argon
    if (replaced) *replaced = std::filesystem::exists(path, e) || std::filesystem::exists(older, e);
    std::ofstream f(path, std::ios::binary);
    f << "ANVIL\t2\n" << serializeMaterial(m);
    f.close();
    if (!f) { if (why) *why = "couldn't write " + path.string(); return false; }
    std::filesystem::remove(older, e);
    return true;
}
std::vector<Material> libraryMaterials(const std::string& folder, std::vector<std::string>* problems) {
    std::vector<Material> out;
    std::error_code e;
    if (folder.empty() || !std::filesystem::is_directory(folder, e)) return out;
    std::vector<std::filesystem::path> files;
    for (const auto& item : std::filesystem::directory_iterator(folder, e))
        if (const std::string ext = item.path().extension().string(); _stricmp(ext.c_str(), ".xmat") == 0 || _stricmp(ext.c_str(), ".anvmat") == 0) files.push_back(item.path()); // .anvmat: from before the app was called Argon
    std::sort(files.begin(), files.end());
    for (const auto& path : files) {
        std::ifstream f(path, std::ios::binary);
        const std::string text((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
        Material m;
        std::string why;
        if (parseMaterial(text, m, &why)) out.push_back(std::move(m));
        else if (problems) problems->push_back(path.filename().string() + ": " + why);
    }
    return out;
}
// How a dimension shows, for a sketch's dimension (id is its number) or a feature's value drawn as one (id is its field).
static void writeDimLook(TextOut& o, const std::string& id, const SkConstraint& c) {
    if (c.placed) o << "skdimpos\t" << id << "\t" << num(c.labelU) << "\t" << num(c.labelV) << "\n";
    const bool attached = c.attachA != 0 || c.attachB != 0;
    if (c.showText >= 0 || c.showArrows >= 0 || c.showCentered >= 0 || c.showOffset >= 0 || c.slid || c.offU != 0 || c.offV != 0 || c.showHead >= 0 || c.showBend >= 0 || attached) {
        o << "skdimstyle\t" << id << "\t" << c.showText << "\t" << c.showArrows << "\t" << c.showCentered << "\t" << c.showOffset << "\t" << (c.slid ? 1 : 0) << "\t" << num(c.offU) << "\t" << num(c.offV);
        if (c.showHead >= 0 || c.showBend >= 0 || attached) o << "\t" << c.showHead << "\t" << c.showBend; // older files have 9 fields
        if (attached) o << "\t" << num(c.attachA) << "\t" << num(c.attachB);
        o << "\n";
    }
    if (c.tolType >= 0 || c.decimals >= 0 || c.tolDecimals >= 0 || c.removeInner >= 0)
        o << "skdimtol\t" << id << "\t" << c.tolType << "\t" << num(c.tolPlus) << "\t" << num(c.tolMinus) << "\t" << c.decimals << "\t" << c.tolDecimals << "\t" << c.removeInner << "\n";
    if (!c.textAbove.empty() || c.textAlign != 1 || c.upperCase) // prefixed: the text may be empty
        o << "skdimtext\t" << id << "\t" << c.textAlign << "\t" << (c.upperCase ? 1 : 0) << "\ta=" << escapeCell(c.textAbove) << "\n";
    if (!c.folder.empty()) o << "skannotfolder\t" << id << "\t" << c.folder << "\n";
}

std::string serializeProject(const Part& p) {
    static thread_local size_t lastSize = 0; // room for the whole text at once, as last time
    TextOut o;
    o.s.reserve(lastSize + 1024);
    o << "ANVIL\t2\n";
    // Names once had their spaces turned into underscores. A file without this line is from then, or has none (parseProject).
    auto under = [](const std::string& name) { return name.find('_') != std::string::npos; };
    if (std::any_of(p.features.begin(), p.features.end(), [&](const Feature& f) { return under(f.name); }) ||
        std::any_of(p.sketches.begin(), p.sketches.end(), [&](const Sketch& s) { return under(s.name) || std::any_of(s.pointNames.begin(), s.pointNames.end(), [&](const auto& n) { return under(n.second); }); }))
        o << "underscores\n";
    for (const Variable& v : p.variables) {
        o << "variable\t" << v.name << "\t" << v.expr;
        if (!v.config.empty() || !v.group.empty() || !v.comment.empty()) o << "\t" << v.config << "\t" << v.group << "\t" << v.comment;
        o << "\n";
    }
    for (const Part::VarGroup& g : p.varGroups) o << "vargroup\t" << g.collection << "\t" << g.name << "\n";
    // Configurations: the active one's variables are live, above, so only the others carry theirs.
    for (const Configuration& c : p.configs) {
        o << "config\t" << c.name << "\t" << (c.name == p.activeConfig ? 1 : 0);
        if (!c.label.empty()) o << "\t" << c.label;
        o << "\n";
        if (c.name == p.activeConfig) continue;
        for (const Variable& v : c.vars) o << "configvariable\t" << v.name << "\t" << v.expr << "\t" << v.group << "\t" << v.comment << "\n";
        for (const std::string& id : c.suppressed) o << "configsuppress\t" << id << "\n";
    }
    for (const Material& m : p.materials) o << serializeMaterial(m);
    for (const auto& [root, name] : p.faceMaterials) o << "facematerial\t" << root << "\t" << name << "\n";
    for (const auto& [key, text] : p.exprs) o << "partexpr\t" << key << "\t" << text << "\n";
    for (size_t i = 0; i < p.cameras.size(); ++i) {
        ViewCamera c = p.cameras[i];
        o << "camera\t" << c.name << "\t" << ((int)i == p.activeCamera ? 1 : 0) << "\t" << (c.aim ? 1 : 0) << "\t" << (c.ortho ? 1 : 0) << "\t" << c.width << "\t" << c.height << "\n";
        for (const char* key : kCameraFields) o << "cameravalue\t" << key << "\t" << num(*cameraField(c, key)) << "\n";
        for (const auto& [key, text] : c.exprs) o << "cameraexpr\t" << key << "\t" << text << "\n";
    }
    for (const Sketch& s : p.sketches) {
        o << "sketch\t" << s.id << "\t" << s.plane << "\t" << num(s.offset) << "\t" << s.nextId << "\t" << s.offsetExpr << "\n";
        if (!s.name.empty()) o << "skname\t" << s.name << "\n";
        for (const auto& [id, name] : s.pointNames) if (std::any_of(s.points.begin(), s.points.end(), [id = id](const SkPoint& q) { return q.id == id; })) o << "skpointname\t" << id << "\t" << name << "\n";
        if (s.hidden) o << "skhidden\t1\n";
        if (s.space) o << "skspace\t1\n";
        if (!s.after.empty()) o << "skafter\t" << s.after << "\n";
        if (!s.folder.empty()) o << "skfolder\t" << s.folder << "\n";
        if (s.plane == 3) {
            o << "skframe\t" << s.face;
            for (const double* v : {s.origin, s.xdir, s.ydir}) for (int i = 0; i < 3; ++i) o << "\t" << num(v[i]);
            o << "\n";
        }
        for (const SkPoint& q : s.points) o << "skpoint\t" << q.id << "\t" << num(q.x) << "\t" << num(q.y) << (s.space ? "\t" + num(q.z) : "") << "\n";
        for (const SkEntity& e : s.entities)
            o << "skentity\t" << e.id << "\t" << (int)e.type << "\t" << e.p0 << "\t" << e.p1 << "\t" << e.p2 << "\t" << num(e.r) << "\t" << (e.construction ? 1 : 0) << "\n";
        for (const SkConstraint& c : s.constraints)
            o << "skconstraint\t" << c.id << "\t" << (int)c.type << "\t" << c.a << "\t" << c.b << "\t" << num(c.value) << "\t" << num(c.value2) << "\t" << c.expr << "\n";
        for (const SkConstraint& c : s.constraints) writeDimLook(o, std::to_string(c.id), c);
        for (const SkConstraint& c : s.constraints) {
            if (c.value3 != 0) o << "skconz\t" << c.id << "\t" << num(c.value3) << "\n";
            if (c.axis) o << "skconaxis\t" << c.id << "\t" << c.axis << "\n";
            for (const SkMirrorPair& m : c.pairs) o << "skconpair\t" << c.id << "\t" << m.a << "\t" << m.b << "\t" << (m.reversed ? 1 : 0) << "\n";
            if (c.driven) o << "skcondriven\t" << c.id << "\n";
            if (c.hidden) o << "skconhidden\t" << c.id << "\n";
            if (c.annotation) o << "skconannot\t" << c.id << "\t" << c.annotation << "\n";
            if (!c.name.empty()) o << "skdimname\t" << c.id << "\t" << escapeCell(c.name) << "\n";
            if (!c.path.empty()) {
                o << "skconpath\t" << c.id << "\t";
                for (size_t k = 0; k < c.path.size(); ++k) o << (k ? "," : "") << c.path[k];
                o << "\n";
            }
        }
        for (const SkConstraint& c : s.constraints)
            if (c.diameter) o << "skcondiameter\t" << c.id << "\n";
            else if (c.radius) o << "skconradius\t" << c.id << "\n";
        for (const SkConstraint& c : s.constraints)
            if (c.arcCond) o << "skconarc\t" << c.id << "\t" << c.arcCond << "\n";
        for (const SkConstraint& c : s.constraints)
            if ((c.type == ConType::Angle || c.type == ConType::Distance) && c.angleRays) o << "skconrays\t" << c.id << "\t" << c.angleRays << "\n"; // a chamfer's distance: bit 1 shows it on its other side
        for (const SkRef& r : s.refs) {
            o << "skref\t" << r.key << "\t" << r.point << "\t" << r.entity;
            if (r.level >= 0) o << "\t" << r.level;
            o << "\n";
        }
        auto ids = [](const std::vector<int>& list) { std::string out; for (int v : list) out += (out.empty() ? "" : ",") + std::to_string(v); return out; };
        for (const SkEntity& e : s.entities) {
            if (!e.ctrl.empty()) o << "skcontrol\t" << e.id << "\t" << ids(e.ctrl) << "\n";
            if (e.infinite) o << "skinfinite\t" << e.id << "\n";
            if (e.type == SkType::Equation) o << "skequation\t" << e.id << "\t" << e.eqX << "\t" << e.eqY << "\t" << e.eqT0 << "\t" << e.eqT1 << "\n";
            if (e.type == SkType::Equation && !e.eqZ.empty()) o << "skequationz\t" << e.id << "\t" << e.eqZ << "\n";
            if (e.type == SkType::Equation && e.eqShape != kSkShapeCustom) { // a spiral or helix, and its settings as key=value
                o << "skshape\t" << e.id << "\t" << e.eqShape;
                for (const auto& [k, v] : e.eqParams) o << "\t" << k << "=" << v;
                o << "\n";
            }
        }
        for (const SkPolygon& g : s.polygons)
            o << "skpolygon\t" << g.id << "\t" << g.center << "\t" << g.circle << "\t" << num(g.sides) << "\t" << ids(g.points) << "\t" << ids(g.lines) << "\t" << g.sidesExpr << "\n";
        for (const SkOffset& f : s.offsets)
            o << "skoffset\t" << f.id << "\t" << num(f.value) << "\t" << (f.flip ? 1 : 0) << "\t" << (f.both ? 1 : 0) << "\t" << (f.negative ? 1 : 0) << "\t" << ids(f.sources) << "\t" << ids(f.curves) << "\t" << ids(f.curves2) << "\t" << f.expr << "\t" << f.dim << "\n";
        for (const SkText& t : s.texts) { // fixed fields, then its settings as key=value
            auto escaped = [](const std::string& text) { // tabs and line ends would break the line
                std::string out;
                for (char ch : text) out += ch == '%' ? "%25" : ch == '\t' ? "%09" : ch == '\n' ? "%0A" : ch == '\r' ? "%0D" : std::string(1, ch);
                return out;
            };
            o << "sktext\t" << t.id << "\t" << t.curve << "\t" << t.anchor << "\t" << ids(t.points) << "\t" << ids(t.curves) << "\ttext=" << escaped(t.text) << "\tfont=" << t.font
              << "\theight=" << num(t.height) << "\tspacing=" << num(t.spacing) << "\tat=" << num(t.at) << "\tangle=" << num(t.angle) << "\talign=" << t.align
              << "\tbelow=" << (t.below ? 1 : 0) << "\treverse=" << (t.reverse ? 1 : 0);
            for (const auto& [key, expr] : {std::pair<const char*, const std::string*>{"heightexpr", &t.heightExpr}, {"spacingexpr", &t.spacingExpr}, {"atexpr", &t.atExpr}, {"angleexpr", &t.angleExpr}})
                if (!expr->empty()) o << "\t" << key << "=" << *expr;
            o << "\n";
        }
        for (const SkPicture& pic : s.pictures) // the file last, since a path may hold anything but a tab or line end
            o << "skpicture\t" << pic.id << "\t" << num(pic.x) << "\t" << num(pic.y) << "\t" << num(pic.width) << "\t" << num(pic.height) << "\t" << num(pic.angle)
              << "\t" << (pic.lockAspect ? 1 : 0) << "\t" << num(pic.transparency) << "\t" << pic.file << "\n";
        for (const SkFormula& f : s.formulas) // the expression last, since it may be empty
            o << "skformula\t" << f.id << "\t" << num(f.x) << "\t" << num(f.y) << "\t" << num(f.size) << "\t" << f.show << "\t" << f.var << "\t" << f.expr << "\n";
        for (const SkPattern& g : s.patterns) { // fixed fields, then its settings as key=value
            o << "skpattern\t" << g.id << "\t" << (g.circular ? 1 : 0) << "\t" << g.dir << "\t" << ids(g.sources) << "\t" << ids(g.points) << "\t" << ids(g.curves)
              << "\tcount=" << num(g.count) << "\tspacing=" << num(g.spacing) << "\tangle=" << num(g.angle) << "\tflip=" << (g.flip ? 1 : 0) << "\tequal=" << (g.equal ? 1 : 0);
            for (const auto& [key, expr] : {std::pair<const char*, const std::string*>{"countexpr", &g.countExpr}, {"spacingexpr", &g.spacingExpr}, {"angleexpr", &g.angleExpr},
                                            {"staggerexpr", &g.staggerExpr}, {"marginexpr", &g.marginExpr},
                                            {"count2expr", &g.count2Expr}, {"spacing2expr", &g.spacing2Expr}, {"angle2expr", &g.angle2Expr}})
                if (!expr->empty()) o << "\t" << key << "=" << *expr;
            if (g.kind > kSkCircular) o << "\tkind=" << g.kind;
            if (g.two) o << "\ttwo=1\tdir2=" << g.dir2 << "\tcount2=" << num(g.count2) << "\tspacing2=" << num(g.spacing2) << "\tangle2=" << num(g.angle2) << "\tflip2=" << (g.flip2 ? 1 : 0);
            if (!g.skip.empty()) o << "\tskip=" << ids(g.skip);
            if (g.off) o << "\toff=" << g.off;
            for (const auto& [what, at] : g.labels) o << "\tlabel=" << what << ":" << num(at.first) << ":" << num(at.second);
            if (g.align) o << "\talign=1";
            if (g.step || g.step2) o << "\tstep=" << g.step << "\tstep2=" << g.step2;
            if (g.axis != 0 || g.axis2 != 1) o << "\taxis=" << g.axis << "\taxis2=" << g.axis2;
            if (g.fromSource) o << "\tfromsource=1";
            if (!g.targets.empty()) o << "\ttargets=" << ids(g.targets);
            if (g.ref) o << "\tref=" << g.ref;
            if (g.kind == kSkFill) o << "\tstagger=" << num(g.stagger) << "\tmargin=" << num(g.margin) << "\tlayout=" << g.layout;
            if (!g.columns.empty()) o << "\tcolumns=" << ids(g.columns);
            for (const std::vector<TableCell>& row : g.rows) o << "\trow=" << rowText(row);
            o << "\n";
        }
    }
    o << "scale\t" << num(p.scale) << "\n";
    if (p.assembly) o << "assembly\t1\n";
    if (!p.contextFile.empty()) { // kept only while a sketch uses the assembly's geometry
        bool used = false;
        for (const Sketch& k : p.sketches) for (const SkRef& r : k.refs) used = used || r.key.find("ctx/") != std::string::npos;
        if (used) o << "context\t" << p.contextFile << "\t" << p.contextComponent << "\n";
    }
    if (p.rollback >= 0) o << "rollback\t" << p.rollback << "\n";
    for (const std::string& plane : p.hiddenPlanes) o << "hiddenplane\t" << plane << "\n";
    for (const std::string& root : p.hiddenRoots) o << "hiddenroot\t" << root << "\n";
    if (!p.defaultMaterial.empty()) o << "defaultmaterial\t" << p.defaultMaterial << "\n";
    for (const auto& [key, rgba] : p.colors) o << "color\t" << key << "\t" << rgba << "\n";
    for (const Part::ColorVar& v : p.colorVars) {
        o << "colorvar\t" << v.name << "\t" << v.rgba;
        if (!v.group.empty() || !v.comment.empty()) o << "\t" << v.group << "\t" << v.comment;
        o << "\n";
    }
    for (const auto& [key, name] : p.colorLinks) o << "colorlink\t" << key << "\t" << name << "\n";
    for (const auto& [plane, b] : p.planeBounds) o << "planesize\t" << plane << "\t" << num(b.u0) << "\t" << num(b.u1) << "\t" << num(b.v0) << "\t" << num(b.v1) << "\n";
    o << "pxPerMeter\t" << num(p.pxPerMeter) << "\n";
    o << "padding\t" << p.paddingPx << "\n";
    for (const auto& [name, n] : p.idCounters) o << "counter\t" << name << "\t" << n << "\n";
    for (const TreeFolder& t : p.folders) o << "folder\t" << t.id << (t.name.empty() ? "" : "\t" + t.name) << "\n";
    for (const TreeFolder& t : p.folders) if (!t.parent.empty()) o << "folderparent\t" << t.id << "\t" << t.parent << "\n";
    for (const auto& [key, mode] : p.edgeModes)
        if (mode != EdgeMode::Auto) o << "edgemode\t" << key << "\t" << (mode == EdgeMode::NoSeam ? "noseam" : "seam") << "\n";
    for (const Feature& f : p.features) {
        o << "feature\t" << f.id << "\t" << kindName(f.kind) << "\t" << opName(f.op);
        for (double v : {f.x, f.y, f.z, f.a, f.b, f.c, f.tiltDeg}) o << "\t" << num(v);
        o << "\t" << f.sides << "\t" << (f.sidesExplicit ? 1 : 0) << "\t" << num(f.seamDeg) << "\t" << num(f.radius) << "\n";
        if (!f.name.empty()) o << "fname\t" << f.name << "\n";
        if (!f.material.empty()) o << "fmaterial\t" << f.material << "\n";
        if (!f.folder.empty()) o << "ffolder\t" << f.folder << "\n";
        if (f.endType) o << "extrudeend\t" << f.endType << "\n";
        if (f.endType == Feature::EndReference || f.endType == Feature::EndUpToSurface || f.endType == Feature::EndUpToBody || endMirrors(f)) o << "endoffset\t" << num(f.endOffset) << (f.mirrorEnd ? "\t1" : "") << "\n";
        if (f.startType) o << "extrudefrom\t" << f.startType << "\t" << num(f.fromDistance) << "\n";
        for (const PlaneRef& r : f.startRefs) o << "startref\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]) << "\n";
        if (f.thin) o << "thin\t" << num(f.thickness) << "\t" << f.thinSide << (f.thinCorner || f.thinSide == 3 ? "\t" + std::to_string(f.thinCorner) : std::string()) << (f.thinSide == 3 ? "\t" + num(f.thickness2) : std::string()) << "\n";
        if (f.thin && f.thinMake != Feature::kThinWall) o << "thinmake\t" << f.thinMake << "\n";
        if (f.draftOn || f.draftAngle != Feature().draftAngle) o << "extrudedraft\t" << (f.draftOn ? 1 : 0) << "\t" << num(f.draftAngle) << "\n";
        if (f.side2 || f.c2 != 1 || !f.planeRefs2.empty())
            o << "side2\t" << (f.side2 ? 1 : 0) << "\t" << f.end2Type << "\t" << num(f.c2) << "\t" << num(f.endOffset2) << "\t" << (f.draft2On ? 1 : 0) << "\t" << num(f.draftAngle2) << "\n";
        for (const PlaneRef& r : f.planeRefs2) o << "side2ref\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]) << "\n";
        for (const PlaneRef& r : f.dirRefs) o << "dirref\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]) << "\n";
        if (f.scopeTouched) o << "scopetouched\t1\n";
        if (f.flipNormal) o << "flipnormal\t1\n";
        if (f.framed) {
            o << "planeframe";
            for (double v : f.frameX) o << "\t" << num(v);
            for (double v : f.frameN) o << "\t" << num(v);
            o << "\n";
        }
        if (f.otherSide) o << "otherside\t1\n";
        if (f.segments > 0) o << "segments\t" << num(f.segments) << "\n";
        if (f.kind == Kind::Fillet || f.kind == Kind::Chamfer) {
            const Feature d;
            if (f.blendType != d.blendType || f.profile != d.profile || f.asymmetric || f.radius2 != d.radius2 || f.radius3 != d.radius3 || f.chamferAngle != d.chamferAngle ||
                f.rho != d.rho || f.conicRadius != d.conicRadius || f.flipSide || !f.tangentPropagation || f.straightTransition || f.partialStart != 0 || f.partialEnd != 0)
                o << "blendopts\t" << f.blendType << "\t" << f.profile << "\t" << (f.asymmetric ? 1 : 0) << "\t" << num(f.radius2) << "\t" << num(f.radius3) << "\t" << num(f.chamferAngle) << "\t"
                  << num(f.rho) << "\t" << num(f.conicRadius) << "\t" << (f.flipSide ? 1 : 0) << "\t" << (f.tangentPropagation ? 1 : 0) << "\t" << (f.straightTransition ? 1 : 0) << "\t"
                  << num(f.partialStart) << "\t" << num(f.partialEnd) << "\n";
            if (f.narrowEnds) o << "narrowends\t1\n";
            for (const Feature::BlendPoint& q : f.varPoints) o << "blendpoint\t" << num(q.t) << "\t" << num(q.r) << "\n";
            for (const std::string& r : f.faceSet1) o << "blendface1\t" << r << "\n";
            for (const std::string& r : f.faceSet2) o << "blendface2\t" << r << "\n";
            for (const std::string& r : f.faceSetCenter) o << "blendfacec\t" << r << "\n";
        }
        for (const std::string& id : f.cutBodies) o << "cutbody\t" << id << "\n";
        for (const std::string& key : f.regions) o << "region\t" << key << "\n";
        if (!f.path.empty()) o << "sweeppath\t" << f.path << "\n";
        for (const std::string& id : f.sections) o << "section\t" << id << "\n";
        for (const std::string& id : f.loftGuides) o << "loftguide\t" << id << "\n";
        if (!f.loftCenter.empty()) o << "loftcenter\t" << f.loftCenter << "\n";
        if (f.loftInfluence || f.loftClosed || f.loftMerge || f.loftMicro || f.loftSections) o << "loftopts\t" << f.loftInfluence << "\t" << f.loftClosed << "\t" << f.loftMerge << "\t" << f.loftMicro << "\t" << f.loftSections << "\n";
        for (size_t c = 0; c < f.loftConnectors.size(); ++c) for (const auto& [sketch, at] : f.loftConnectors[c]) o << "loftconnector\t" << c << "\t" << sketch << "\t" << at.first << "\t" << num(at.second) << "\n";
        for (const auto& [sketch, point] : f.loftStarts) o << "loftstart\t" << sketch << "\t" << point << "\n";
        for (int i = 0; i < 2 + (int)f.loftGuideEnds.size(); ++i) {
            const Feature::LoftEnd& e = i < 2 ? f.loftEnds[i] : f.loftGuideEnds[i - 2];
            for (const auto& [point, length] : e.lengths) o << "loftendlength\t" << i << "\t" << point << "\t" << num(length) << "\n";
            if (!e.type && e.length == 1 && !e.angle && !e.flip && e.dir.empty()) continue;
            o << "loftend\t" << i << "\t" << e.type << "\t" << num(e.length) << "\t" << num(e.angle) << "\t" << e.flip;
            for (const PlaneRef& r : e.dir) { o << "\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]); }
            o << "\n";
        }
        for (const std::string& id : f.patternTargets) o << "patterntarget\t" << id << "\n";
        for (const std::string& root : f.patternBodies) o << "patternbody\t" << root << "\n";
        for (const std::string& root : f.patternFaces) o << "patternface\t" << root << "\n";
        for (const std::string& root : f.boolTargets) o << "booltarget\t" << root << "\n";
        for (const std::string& root : f.boolTools) o << "booltool\t" << root << "\n";
        if (f.kind == Kind::Boolean) o << "boolopts\t" << f.boolOp << "\t" << (f.keepTools ? 1 : 0) << "\n";
        for (const std::string& root : f.deleteRoots) o << "deleteroot\t" << root << "\n";
        if (f.kind == Kind::DeleteFace) o << "deletemode\t" << f.deleteMode << "\n";
        for (const std::string& root : f.splitTargets) o << "splittarget\t" << root << "\n";
        for (const std::string& root : f.splitFaces) o << "splitface\t" << root << "\n";
        for (const std::string& root : f.splitTools) o << "splittool\t" << root << "\n";
        if (f.kind == Kind::SplitLine && f.splitType != Feature::kSplitProjection) o << "splittype\t" << f.splitType << "\n";
        if (f.kind == Kind::SplitLine || f.kind == Kind::ProjectCurve) o << "splitway\t" << f.splitWay << "\n";
        if (f.kind == Kind::SplitLine && (f.keepSurfaces || f.splitUseTools)) o << "splitopts\t" << (f.keepSurfaces ? 1 : 0) << "\t" << (f.splitUseTools ? 1 : 0) << "\n";
        if (!f.projectOnto.empty()) o << "projectonto\t" << f.projectOnto << "\n";
        for (const std::string& root : f.projectFaces) o << "projectface\t" << root << "\n";
        for (const std::string& root : f.shellFaces) o << "shellface\t" << root << "\n";
        if (f.kind == Kind::Shell) o << "shellopts\t" << num(f.thickness) << "\t" << (f.shellOutward ? 1 : 0) << "\n";
        if (f.suppressed) o << "suppressed\t1\n";
        if (f.bakeOnly) o << "bakeonly\t1\n";
        for (const auto& [key, c] : f.annotations) {
            if (c.annotation == kAnnotNone) continue;
            o << "annotation\t" << key << "\t" << c.annotation << "\n";
            writeDimLook(o, key, c);
        }
        if (f.kind == Kind::Component || f.kind == Kind::InsertPart) o << "compfile\t" << f.file << "\t" << (f.fixed ? 1 : 0) << "\n";
        for (const std::string& root : f.mateFaces) o << "mateface\t" << root << "\n";
        if (f.kind == Kind::Mate) o << "mate\t" << f.mateType << "\n";
        for (const std::string& root : f.draftFaces) o << "draftface\t" << root << "\n";
        if (f.surface) o << "surface\t" << (f.capEnds ? 1 : 0) << "\n";
        for (const std::string& root : f.surfaceFaces) o << "surfaceface\t" << root << "\n";
        if (f.kind == Kind::Thicken || f.kind == Kind::Knit) o << "surfaceopts\t" << (f.makeSolid ? 1 : 0) << "\t" << (f.mergeFaces ? 1 : 0) << "\t" << num(f.tolerance) << "\t" << num(f.thickness) << "\t" << f.thinSide << "\t" << (f.keepSurfaces ? 1 : 0) << "\n";
        if (f.kind == Kind::FillSurface || f.kind == Kind::BlendSurface) {
            o << "patch\t" << f.contact << "\t" << f.contact2 << "\t" << num(f.pull1) << "\t" << num(f.pull2) << "\t" << (f.flipNormal ? 1 : 0) << "\n";
            for (const auto& [key, e] : f.patchEdges) if (e.contact >= 0 || e.other) o << "patchedge\t" << key << "\t" << e.contact << "\t" << (e.other ? 1 : 0) << "\n";
        }
        if (f.kind == Kind::LinearPattern || f.kind == Kind::CircularPattern) o << "patternaxis\t" << f.axis << "\n";
        if (f.kind == Kind::CurvePattern || f.kind == Kind::FillPattern)
            o << "patternopts\t" << (f.patternEqual ? 1 : 0) << "\t" << (f.patternAlign ? 1 : 0) << "\t" << f.fillLayout << "\t" << num(f.fillStagger) << "\t" << num(f.fillMargin) << "\n";
        if (f.kind == Kind::SketchPattern && f.constructionPoints != 2) o << "patternpoints\t" << f.constructionPoints << "\n";
        if (f.spread || f.spread2) o << "spread\t" << f.spread << "\t" << f.spread2 << "\n";
        if (f.kind == Kind::Measure) o << "measures\t" << f.measure << "\n";
        if (f.alongCurve) o << "pointalong\t" << (f.withEnds ? 1 : 0) << "\t" << num(f.fromDistance) << "\n";
        if (f.patternTwo || f.patternEach) o << "patterngrid\t" << (f.patternTwo ? 1 : 0) << "\t" << num(f.count2) << "\t" << num(f.spacing2) << "\t" << (f.flip2 ? 1 : 0) << "\t" << f.axis2 << "\t" << (f.patternEach ? 1 : 0) << "\n";
        for (const PlaneRef& r : f.refs2) o << "patterndir2\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]) << "\n";
        for (int key : f.patternSkip) o << "patternskip\t" << key << "\n";
        for (const std::string& column : f.tableColumns) o << "tablecolumn\t" << escapeCell(column) << "\n";
        for (const std::vector<TableCell>& row : f.table) {
            o << "tablerow";
            for (const TableCell& cell : row) o << "\t" << num(cell.value) << "\t" << escapeCell(cell.expr);
            o << "\n";
        }
        if (f.kind == Kind::MoveCopy) o << "moveopts\t" << num(f.moveScale) << "\t" << num(f.moveCount) << "\t" << (f.moveCopy ? 1 : 0) << "\t" << f.movePivot << "\n";
        for (double d : f.extraSeamsDeg) o << "seam\t" << num(d) << "\n";
        for (const EdgeRef& e : f.edges) o << "edge\t" << e.a << "\t" << e.b << "\n";
        for (const PlaneRef& r : f.planeRefs) {
            o << "planeref\t" << (int)r.type << "\t" << r.key << "\t" << num(r.hint[0]) << "\t" << num(r.hint[1]) << "\t" << num(r.hint[2]) << "\n";
            if (r.rel) o << "planerel\t" << r.rel << "\t" << num(r.view[0]) << "\t" << num(r.view[1]) << "\t" << num(r.view[2]) << "\n"; // the reference above's
        }
        if (!f.sketch.empty()) o << "profile\t" << f.sketch << "\t" << f.axis << "\n";
        for (const auto& [key, text] : f.exprs) o << "expr\t" << key << "\t" << text << "\n";
    }
    lastSize = o.s.size();
    return std::move(o.s);
}

bool parseProject(const std::string& text, Part& out, std::string* error) {
    auto fail = [&](int line, const std::string& why) {
        if (error) *error = "Project file, line " + std::to_string(line) + ": " + why;
        return false;
    };
    Part p;
    // What a dimension's look line is about: a value of the last feature, by its field, or the last sketch's dimension, by
    // its number (nullptr when it's gone). False when the line names nothing.
    auto dimLook = [&](const std::string& id, SkConstraint*& k) {
        k = nullptr;
        if (!p.features.empty()) { const auto at = p.features.back().annotations.find(id); if (at != p.features.back().annotations.end()) { k = &at->second; return true; } }
        int number = 0;
        if (p.sketches.empty() || !toI(id, number)) return false;
        for (SkConstraint& c : p.sketches.back().constraints) if (c.id == number) k = &c;
        return true;
    };
    // Some editors start a UTF-8 file with a byte order mark, which isn't part of the header.
    std::istringstream in(text.rfind("\xEF\xBB\xBF", 0) == 0 ? text.substr(3) : text);
    std::string line;
    int n = 0;
    bool header = false, underscores = false; // underscores: those in names were typed
    std::set<std::string> withEndOffset; // features saved since the end offset got its own line
    std::map<std::string, std::map<std::string, std::string>> oldConfigValues; // configvar lines: configuration, name, value
    while (std::getline(in, line)) {
        ++n;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        std::vector<std::string> c = splitTabs(line);
        if (header && c[0] == "underscores") { underscores = true; continue; }
        // Blend options, apart from the long chain below (the compiler limits how deep it may nest).
        if (header && (c[0] == "blendopts" || c[0] == "blendpoint" || c[0] == "blendface1" || c[0] == "blendface2" || c[0] == "blendfacec" || c[0] == "narrowends")) {
            if (p.features.empty()) return fail(n, "blend options before any feature.");
            Feature& f = p.features.back();
            if (c[0] == "blendopts" && c.size() == 14) {
                int asym = 0, flip = 0, tangent = 1, straight = 0;
                if (!toI(c[1], f.blendType) || !toI(c[2], f.profile) || !toI(c[3], asym) || !toD(c[4], f.radius2) || !toD(c[5], f.radius3) || !toD(c[6], f.chamferAngle) ||
                    !toD(c[7], f.rho) || !toD(c[8], f.conicRadius) || !toI(c[9], flip) || !toI(c[10], tangent) || !toI(c[11], straight) || !toD(c[12], f.partialStart) || !toD(c[13], f.partialEnd))
                    return fail(n, "bad blend options.");
                if (!(f.rho > 0 && f.rho < 1)) f.rho = f.rho > 0.5 ? 0.95 : 0.05; // the box took any number once, and those were built as this
                f.asymmetric = asym; f.flipSide = flip; f.tangentPropagation = tangent; f.straightTransition = straight;
            } else if (c[0] == "narrowends" && c.size() == 2) {
                int on = 0;
                if (!toI(c[1], on)) return fail(n, "bad open ends of a blend.");
                f.narrowEnds = on != 0;
            } else if (c[0] == "blendpoint" && c.size() == 3) {
                Feature::BlendPoint q;
                if (!toD(c[1], q.t) || !toD(c[2], q.r)) return fail(n, "bad variable fillet point.");
                f.varPoints.push_back(q);
            } else if (c.size() == 2) (c[0] == "blendface1" ? f.faceSet1 : c[0] == "blendface2" ? f.faceSet2 : f.faceSetCenter).push_back(c[1]);
            else return fail(n, "bad blend line.");
            continue;
        }
        if (header && c[0] == "planeframe" && c.size() == 7) { // on its own: the chain below is as deep as the compiler takes
            if (p.features.empty()) return fail(n, "a plane's frame without a feature.");
            Feature& f = p.features.back();
            for (int i = 0; i < 3; ++i) if (!toD(c[1 + i], f.frameX[i]) || !toD(c[4 + i], f.frameN[i])) return fail(n, "bad plane frame.");
            f.framed = true;
            continue;
        }
        if (!header) {
            int version = 0;
            if ((c[0] != "ANVIL" && c[0] != "CMPROJECT") || c.size() != 2 || !toI(c[1], version)) return fail(n, "this is not an Argon project.");
            if (version < 1 || version > 2) return fail(n, "project version " + c[1] + " is newer than this app.");
            header = true;
        } else if (c[0] == "variable" && (c.size() == 3 || c.size() == 6)) {
            p.variables.push_back({c[1], c[2]});
            if (c.size() == 6) { p.variables.back().config = c[3]; p.variables.back().group = c[4]; p.variables.back().comment = c[5]; }
        } else if (c[0] == "vargroup" && c.size() == 3) {
            addVariableGroup(p, c[1], c[2]);
        } else if (c[0] == "config" && (c.size() == 3 || c.size() == 4)) {
            p.configs.push_back({c[1], {}, {}, c.size() == 4 ? c[3] : std::string()});
            if (c[2] == "1") p.activeConfig = c[1];
        } else if (c[0] == "configvariable" && c.size() == 5) {
            if (p.configs.empty()) return fail(n, "a configuration variable without a configuration.");
            p.configs.back().vars.push_back({c[1], c[2], p.configs.back().name, c[3], c[4]});
        } else if (c[0] == "configvar" && c.size() == 3) { // older files: a configuration's value of a shared variable
            if (p.configs.empty()) return fail(n, "a configuration value without a configuration.");
            oldConfigValues[p.configs.back().name][c[1]] = c[2];
        } else if (c[0] == "configsuppress" && c.size() == 2) {
            if (p.configs.empty()) return fail(n, "a configuration's suppressed feature without a configuration.");
            p.configs.back().suppressed.push_back(c[1]);
        } else if (c[0] == "material" && (c.size() == 5 || c.size() == 10 || c.size() == 11)) { // color only in the first files; grain last, when set
            Material m;
            m.name = c[1];
            for (int k = 0; k < 3; ++k) { if (!toD(c[2 + k], m.color[k])) return fail(n, "bad material color."); }
            if (c.size() >= 10) {
                double* v[] = {&m.metallic, &m.roughness, &m.specular, &m.transparency, &m.ior};
                for (int k = 0; k < 5; ++k) if (!toD(c[5 + k], *v[k])) return fail(n, "bad material value.");
            }
            if (c.size() == 11 && !toD(c[10], m.grain)) return fail(n, "bad material grain.");
            if (m.name.empty()) return fail(n, "a material needs a name.");
            p.materials.push_back(m);
        } else if (c[0] == "mgraph" || c[0] == "mnode" || c[0] == "mvalue" || c[0] == "mexpr" || c[0] == "mstop" || c[0] == "mlink" || c[0] == "mfile" || c[0] == "mframe" || c[0] == "mname" || c[0] == "mpin" || c[0] == "mpreview") {
            // The last material's nodes.
            if (p.materials.empty()) return fail(n, "material nodes without a material.");
            ShaderGraph& gr = p.materials.back().graph;
            auto toF = [&](const std::string& s, float& v) { double d = 0; if (!toD(s, d)) return false; v = (float)d; return true; };
            int id = 0;
            if (c[0] == "mpreview") {
                int& shape = p.materials.back().preview;
                if (c.size() != 2 || !toI(c[1], shape) || shape < 0 || shape > 2) return fail(n, "bad material preview shape.");
            } else if (c[0] == "mgraph" && c.size() == 2) {
                if (!toI(c[1], gr.nextId)) return fail(n, "bad material graph.");
            } else if (c[0] == "mnode" && c.size() == 6) {
                ShaderNode sn;
                if (!toI(c[1], sn.id) || !toF(c[3], sn.x) || !toF(c[4], sn.y) || !toI(c[5], sn.option)) return fail(n, "bad material node.");
                sn.type = c[2];
                gr.nodes.push_back(sn);
                gr.nextId = std::max(gr.nextId, sn.id + 1);
            } else if ((c[0] == "mvalue" && c.size() == 6) || (c[0] == "mexpr" && c.size() == 4) || (c[0] == "mstop" && c.size() == 6) || ((c[0] == "mfile" || c[0] == "mname" || c[0] == "mpin") && c.size() == 3)) {
                if (!toI(c[1], id)) return fail(n, "bad material node value.");
                ShaderNode* sn = nullptr;
                for (ShaderNode& x : gr.nodes) if (x.id == id) sn = &x;
                if (!sn) return fail(n, "a value of a material node that isn't there.");
                if (c[0] == "mexpr") sn->exprs[c[2]] = c[3];
                else if (c[0] == "mfile") sn->file = c[2];
                else if (c[0] == "mname") sn->name = c[2];
                else if (c[0] == "mpin") gr.pins.push_back({id, c[2] == "*" ? std::string() : c[2]});
                else if (c[0] == "mvalue") {
                    std::array<float, 3> v{};
                    for (int k = 0; k < 3; ++k) if (!toF(c[3 + k], v[k])) return fail(n, "bad material node value.");
                    sn->values[c[2]] = v;
                } else {
                    std::array<float, 4> s{};
                    for (int k = 0; k < 4; ++k) if (!toF(c[2 + k], s[k])) return fail(n, "bad color ramp stop.");
                    sn->stops.push_back(s);
                }
            } else if (c[0] == "mlink" && (c.size() == 5 || c.size() == 6)) {
                ShaderLink l;
                if (!toI(c[1], l.from) || !toI(c[3], l.to) || (c.size() == 6 && !toI(c[5], l.place))) return fail(n, "bad material link.");
                l.fromSocket = c[2];
                l.toSocket = c[4];
                gr.links.push_back(l);
            } else if (c[0] == "mframe" && c.size() >= 7) { // its title and text may be empty
                ShaderFrame f;
                int color = 0;
                if (!toI(c[1], f.id) || !toF(c[2], f.x) || !toF(c[3], f.y) || !toF(c[4], f.w) || !toF(c[5], f.h) || !toI(c[6], color)) return fail(n, "bad material frame.");
                auto lines = [](const std::string& s) {
                    std::string r;
                    for (size_t i = 0; i < s.size(); ++i) { if (s[i] == '\\' && i + 1 < s.size()) { ++i; r += s[i] == 'n' ? '\n' : s[i]; } else r += s[i]; }
                    return r;
                };
                f.color = (unsigned)color & 0xFFFFFF;
                if (c.size() > 7) f.title = lines(c[7]);
                if (c.size() > 8) f.text = lines(c[8]);
                gr.frames.push_back(f);
                gr.nextId = std::max(gr.nextId, f.id + 1);
            } else return fail(n, "bad material node line.");
        } else if (c[0] == "facematerial" && c.size() == 3) {
            p.faceMaterials[c[1]] = c[2];
        } else if (c[0] == "partexpr" && c.size() == 3) {
            p.exprs[c[1]] = c[2];
        } else if (c[0] == "camera" && c.size() == 7) {
            ViewCamera cam;
            cam.name = c[1];
            if (!toI(c[5], cam.width) || !toI(c[6], cam.height) || cam.width < 1 || cam.height < 1 || cam.width > 16384 || cam.height > 16384) return fail(n, "bad camera size.");
            cam.aim = c[3] == "1";
            cam.ortho = c[4] == "1";
            if (c[2] == "1") p.activeCamera = (int)p.cameras.size();
            p.cameras.push_back(cam);
        } else if ((c[0] == "cameravalue" || c[0] == "cameraexpr") && c.size() == 3) {
            if (p.cameras.empty()) return fail(n, "a camera's value without a camera.");
            double* v = cameraField(p.cameras.back(), c[1]);
            if (!v) return fail(n, "unknown camera value " + c[1] + ".");
            if (c[0] == "cameraexpr") p.cameras.back().exprs[c[1]] = c[2];
            else if (!toD(c[2], *v)) return fail(n, "bad camera value.");
        } else if (c[0] == "sketch" && c.size() == 6) {
            Sketch s;
            s.id = c[1];
            s.offsetExpr = c[5];
            if (s.id.empty() || !toI(c[2], s.plane) || s.plane < 0 || s.plane > 3 || !toD(c[3], s.offset) || !toI(c[4], s.nextId)) return fail(n, "bad sketch.");
            if (findSketch(p, s.id)) return fail(n, "duplicate sketch " + s.id + ".");
            p.sketches.push_back(std::move(s));
        } else if (c[0] == "skframe" && c.size() == 11) {
            if (p.sketches.empty()) return fail(n, "a sketch frame without a sketch.");
            Sketch& s = p.sketches.back();
            s.face = c[1];
            double* v[] = {s.origin, s.xdir, s.ydir};
            for (int k = 0; k < 9; ++k) if (!toD(c[2 + k], v[k / 3][k % 3])) return fail(n, "bad sketch frame.");
        } else if (c[0] == "skspace" && c.size() == 2) {
            if (p.sketches.empty()) return fail(n, "a 3D sketch line without a sketch.");
            p.sketches.back().space = c[1] == "1";
        } else if (c[0] == "skconz" && c.size() == 3) {
            int id = 0;
            double z = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toD(c[2], z)) return fail(n, "bad sketch constraint height.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.value3 = z;
        } else if (c[0] == "skpoint" && (c.size() == 4 || c.size() == 5)) { // 5: in a 3D sketch, with its z
            SkPoint q;
            if (p.sketches.empty() || !toI(c[1], q.id) || !toD(c[2], q.x) || !toD(c[3], q.y) || (c.size() == 5 && !toD(c[4], q.z))) return fail(n, "bad sketch point.");
            p.sketches.back().points.push_back(q);
        } else if (c[0] == "skentity" && c.size() == 8) {
            SkEntity e;
            int type = 0, constr = 0;
            if (p.sketches.empty() || !toI(c[1], e.id) || !toI(c[2], type) || type < 0 || type > (int)SkType::Equation || !toI(c[3], e.p0) || !toI(c[4], e.p1) || !toI(c[5], e.p2) || !toD(c[6], e.r) || !toI(c[7], constr))
                return fail(n, "bad sketch curve.");
            e.type = (SkType)type;
            e.construction = constr != 0;
            const Sketch& s = p.sketches.back();
            if (!findPoint(s, e.p0) || (e.type != SkType::Circle && !findPoint(s, e.p1)) || (e.type == SkType::Arc && !findPoint(s, e.p2))) return fail(n, "a sketch curve uses a missing point.");
            p.sketches.back().entities.push_back(e);
        } else if (c[0] == "skconstraint" && c.size() == 8) {
            SkConstraint k;
            int type = 0;
            if (p.sketches.empty() || !toI(c[1], k.id) || !toI(c[2], type) || type < 0 || type > (int)ConType::FixZ || type == (int)ConType::Leader || !toI(c[3], k.a) || !toI(c[4], k.b) || !toD(c[5], k.value) || !toD(c[6], k.value2))
                return fail(n, "bad sketch constraint.");
            k.type = (ConType)type;
            k.expr = c[7];
            // Angles were signed before angleRays: a negative one is the same angle clockwise.
            if (k.type == ConType::Angle && k.value < 0 && k.expr.empty()) { k.value = -k.value; k.angleRays = kAngleCw; }
            p.sketches.back().constraints.push_back(k);
        } else if (c[0] == "skpolygon" && c.size() == 8) {
            SkPolygon g;
            auto ids = [](const std::string& text, std::vector<int>& out) {
                for (size_t i = 0; i < text.size();) { size_t j = text.find(',', i); if (j == std::string::npos) j = text.size(); out.push_back(std::atoi(text.substr(i, j - i).c_str())); i = j + 1; }
            };
            if (p.sketches.empty() || !toI(c[1], g.id) || !toI(c[2], g.center) || !toI(c[3], g.circle) || !toD(c[4], g.sides)) return fail(n, "bad sketch polygon.");
            ids(c[5], g.points);
            ids(c[6], g.lines);
            g.sidesExpr = c[7];
            const Sketch& s = p.sketches.back();
            bool whole = findEntity(s, g.circle) && g.points.size() == g.lines.size() && g.lines.size() >= 3;
            for (int line : g.lines) whole = whole && findEntity(s, line);
            if (!whole) return fail(n, "a sketch polygon uses a missing curve.");
            p.sketches.back().polygons.push_back(g);
        } else if (c[0] == "skcontrol" && c.size() == 3) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad curve control points.");
            bool found = false;
            for (SkEntity& e : p.sketches.back().entities) {
                if (e.id != id) continue;
                found = true;
                for (size_t i = 0; i < c[2].size();) { size_t j = c[2].find(',', i); if (j == std::string::npos) j = c[2].size(); e.ctrl.push_back(std::atoi(c[2].substr(i, j - i).c_str())); i = j + 1; }
                for (int point : e.ctrl) if (!findPoint(p.sketches.back(), point)) return fail(n, "a curve's control point is missing.");
            }
            if (!found) return fail(n, "control points for a missing curve.");
        } else if (c[0] == "skequation" && c.size() == 6) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad equation curve.");
            for (SkEntity& e : p.sketches.back().entities) if (e.id == id) { e.eqX = c[2]; e.eqY = c[3]; e.eqT0 = c[4]; e.eqT1 = c[5]; }
        } else if (c[0] == "skequationz" && c.size() == 3) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad equation curve height.");
            for (SkEntity& e : p.sketches.back().entities) if (e.id == id) e.eqZ = c[2];
        } else if (c[0] == "skshape" && c.size() >= 3) {
            int id = 0, shape = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], shape)) return fail(n, "bad spiral or helix.");
            for (SkEntity& e : p.sketches.back().entities) {
                if (e.id != id) continue;
                e.eqShape = shape;
                for (size_t k = 3; k < c.size(); ++k) { const size_t eq = c[k].find('='); if (eq != std::string::npos) e.eqParams[c[k].substr(0, eq)] = c[k].substr(eq + 1); }
            }
        } else if (c[0] == "skoffset" && (c.size() == 10 || c.size() == 11)) { // 11: its dimension's id
            SkOffset f;
            int flip = 0, both = 0, negative = 0;
            auto ids = [](const std::string& text, std::vector<int>& out) {
                for (size_t i = 0; i < text.size();) { size_t j = text.find(',', i); if (j == std::string::npos) j = text.size(); out.push_back(std::atoi(text.substr(i, j - i).c_str())); i = j + 1; }
            };
            if (p.sketches.empty() || !toI(c[1], f.id) || !toD(c[2], f.value) || !toI(c[3], flip) || !toI(c[4], both) || !toI(c[5], negative)) return fail(n, "bad sketch offset.");
            f.flip = flip != 0; f.both = both != 0; f.negative = negative != 0;
            ids(c[6], f.sources);
            ids(c[7], f.curves);
            ids(c[8], f.curves2);
            f.expr = c[9];
            if (c.size() == 11 && !toI(c[10], f.dim)) return fail(n, "bad sketch offset.");
            f.builtValue = f.value; f.builtFlip = f.flip != f.negative; f.builtBoth = f.both; // the saved curves already are this
            const Sketch& s = p.sketches.back();
            bool whole = !f.sources.empty() && !f.curves.empty();
            for (const std::vector<int>* list : {&f.sources, &f.curves, &f.curves2}) for (int id : *list) whole = whole && findEntity(s, id);
            if (!whole) return fail(n, "a sketch offset uses a missing curve.");
            p.sketches.back().offsets.push_back(f);
        } else if (c[0] == "skpicture" && c.size() >= 10) {
            SkPicture pic;
            int lock = 1;
            if (p.sketches.empty() || !toI(c[1], pic.id) || !toD(c[2], pic.x) || !toD(c[3], pic.y) || !toD(c[4], pic.width) || !toD(c[5], pic.height) ||
                !toD(c[6], pic.angle) || !toI(c[7], lock) || !toD(c[8], pic.transparency)) return fail(n, "bad sketch picture.");
            pic.lockAspect = lock != 0;
            pic.file = c[9];
            p.sketches.back().pictures.push_back(pic);
        } else if (c[0] == "skformula" && c.size() >= 7) {
            SkFormula f;
            if (p.sketches.empty() || !toI(c[1], f.id) || !toD(c[2], f.x) || !toD(c[3], f.y) || !toD(c[4], f.size) || !toI(c[5], f.show)) return fail(n, "bad sketch formula.");
            f.var = c[6];
            if (c.size() > 7) f.expr = c[7];
            p.sketches.back().formulas.push_back(f);
        } else if (c[0] == "sktext" && c.size() >= 6) {
            SkText t;
            auto ids = [](const std::string& text, std::vector<int>& out) {
                for (size_t i = 0; i < text.size();) { size_t j = text.find(',', i); if (j == std::string::npos) j = text.size(); out.push_back(std::atoi(text.substr(i, j - i).c_str())); i = j + 1; }
            };
            if (p.sketches.empty() || !toI(c[1], t.id) || !toI(c[2], t.curve) || !toI(c[3], t.anchor)) return fail(n, "bad sketch text.");
            ids(c[4], t.points);
            ids(c[5], t.curves);
            for (size_t k = 6; k < c.size(); ++k) {
                const size_t eq = c[k].find('=');
                if (eq == std::string::npos) continue;
                const std::string key = c[k].substr(0, eq), value = c[k].substr(eq + 1);
                double d = 0;
                if (key == "text") {
                    t.text.clear();
                    for (size_t i = 0; i < value.size(); ++i) {
                        if (value[i] == '%' && i + 2 < value.size()) { t.text += (char)std::strtol(value.substr(i + 1, 2).c_str(), nullptr, 16); i += 2; }
                        else t.text += value[i];
                    }
                } else if (key == "font") t.font = value.rfind("AnvilSans-", 0) == 0 ? "ArgonSans-" + value.substr(10) : value; // the font's name before the app was called Argon
                else if (key == "height" && toD(value, d)) t.height = d;
                else if (key == "spacing" && toD(value, d)) t.spacing = d;
                else if (key == "at" && toD(value, d)) t.at = d;
                else if (key == "angle" && toD(value, d)) t.angle = d;
                else if (key == "align") t.align = std::atoi(value.c_str());
                else if (key == "below") t.below = value == "1";
                else if (key == "reverse") t.reverse = value == "1";
                else if (key == "heightexpr") t.heightExpr = value;
                else if (key == "spacingexpr") t.spacingExpr = value;
                else if (key == "atexpr") t.atExpr = value;
                else if (key == "angleexpr") t.angleExpr = value;
            }
            const Sketch& s = p.sketches.back();
            bool whole = true;
            for (int id : t.curves) whole = whole && findEntity(s, id);
            for (int id : t.points) whole = whole && findPoint(s, id);
            if (!whole) return fail(n, "a sketch text uses a missing curve or point.");
            if (t.curve && !findEntity(s, t.curve)) t.curve = 0;
            if (t.anchor && !findPoint(s, t.anchor)) t.anchor = 0;
            p.sketches.back().texts.push_back(t);
        } else if (c[0] == "skpattern" && c.size() >= 7) {
            SkPattern g;
            int circular = 0;
            auto ids = [](const std::string& text, std::vector<int>& out) {
                for (size_t i = 0; i < text.size();) { size_t j = text.find(',', i); if (j == std::string::npos) j = text.size(); out.push_back(std::atoi(text.substr(i, j - i).c_str())); i = j + 1; }
            };
            if (p.sketches.empty() || !toI(c[1], g.id) || !toI(c[2], circular) || !toI(c[3], g.dir)) return fail(n, "bad sketch pattern.");
            g.circular = circular != 0;
            ids(c[4], g.sources);
            ids(c[5], g.points);
            ids(c[6], g.curves);
            for (size_t k = 7; k < c.size(); ++k) {
                const size_t eq = c[k].find('=');
                if (eq == std::string::npos) continue;
                const std::string key = c[k].substr(0, eq), value = c[k].substr(eq + 1);
                double d = 0;
                if (key == "count" && toD(value, d)) g.count = d;
                else if (key == "spacing" && toD(value, d)) g.spacing = d;
                else if (key == "angle" && toD(value, d)) g.angle = d;
                else if (key == "flip") g.flip = value == "1";
                else if (key == "equal") g.equal = value == "1";
                else if (key == "skip") ids(value, g.skip);
                else if (key == "off") g.off = std::atoi(value.c_str());
                else if (key == "label") {
                    const size_t i = value.find(':'), j = i == std::string::npos ? i : value.find(':', i + 1);
                    double u = 0, v = 0;
                    if (j != std::string::npos && toD(value.substr(i + 1, j - i - 1), u) && toD(value.substr(j + 1), v)) g.labels[std::atoi(value.c_str())] = {u, v};
                }
                else if (key == "two") g.two = value == "1";
                else if (key == "dir2") g.dir2 = std::atoi(value.c_str());
                else if (key == "count2" && toD(value, d)) g.count2 = d;
                else if (key == "spacing2" && toD(value, d)) g.spacing2 = d;
                else if (key == "angle2" && toD(value, d)) g.angle2 = d;
                else if (key == "flip2") g.flip2 = value == "1";
                else if (key == "count2expr") g.count2Expr = value;
                else if (key == "spacing2expr") g.spacing2Expr = value;
                else if (key == "angle2expr") g.angle2Expr = value;
                else if (key == "countexpr") g.countExpr = value;
                else if (key == "spacingexpr") g.spacingExpr = value;
                else if (key == "angleexpr") g.angleExpr = value;
                else if (key == "staggerexpr") g.staggerExpr = value;
                else if (key == "marginexpr") g.marginExpr = value;
                else if (key == "kind") g.kind = std::atoi(value.c_str());
                else if (key == "align") g.align = value == "1";
                else if (key == "targets") ids(value, g.targets);
                else if (key == "ref") g.ref = std::atoi(value.c_str());
                else if (key == "stagger" && toD(value, d)) g.stagger = d;
                else if (key == "margin" && toD(value, d)) g.margin = d;
                else if (key == "layout") g.layout = std::atoi(value.c_str());
                else if (key == "columns") ids(value, g.columns);
                else if (key == "row") {
                    std::vector<TableCell> row;
                    for (size_t i = 0; i < value.size();) {
                        size_t j = value.find('|', i);
                        if (j == std::string::npos) j = value.size();
                        const std::string cell = value.substr(i, j - i);
                        const size_t colon = cell.find(':');
                        TableCell tc;
                        toD(cell.substr(0, colon), tc.value);
                        if (colon != std::string::npos) tc.expr = unescapeCell(cell.substr(colon + 1));
                        row.push_back(tc);
                        i = j + 1;
                    }
                    g.rows.push_back(row);
                }
                if (key == "step") g.step = std::clamp(std::atoi(value.c_str()), 0, (int)kStepTotal); // apart from the chain above: the compiler allows no longer one
                if (key == "step2") g.step2 = std::clamp(std::atoi(value.c_str()), 0, (int)kStepTotal);
                if (key == "axis") g.axis = std::clamp(std::atoi(value.c_str()), 0, 2);
                if (key == "axis2") g.axis2 = std::clamp(std::atoi(value.c_str()), 0, 2);
                if (key == "fromsource") g.fromSource = value == "1";
            }
            if (g.kind == kSkLinear && g.circular) g.kind = kSkCircular;
            g.circular = g.kind == kSkCircular;
            if (g.kind < kSkLinear || g.kind > kSkTable) return fail(n, "a sketch pattern of an unknown kind.");
            const Sketch& s = p.sketches.back();
            bool whole = true;
            for (int id : g.curves) whole = whole && findEntity(s, id);
            for (int id : g.points) whole = whole && findPoint(s, id);
            if (!whole) return fail(n, "a sketch pattern uses a missing curve or point.");
            p.sketches.back().patterns.push_back(g);
        } else if (c[0] == "skdimpos" && c.size() == 4) {
            double u = 0, v = 0;
            SkConstraint* k = nullptr;
            if (!dimLook(c[1], k) || !toD(c[2], u) || !toD(c[3], v)) return fail(n, "bad dimension position.");
            if (k) { k->placed = true; k->labelU = u; k->labelV = v; }
        } else if (c[0] == "skdimstyle" && (c.size() == 9 || c.size() == 11 || c.size() == 13)) {
            SkConstraint* k = nullptr;
            int text = 0, arrows = 0, centered = 0, offset = 0, slid = 0, head = -1, bend = -1;
            double u = 0, v = 0, attachA = 0, attachB = 0;
            if (!dimLook(c[1], k) || !toI(c[2], text) || !toI(c[3], arrows) || !toI(c[4], centered) || !toI(c[5], offset) || !toI(c[6], slid) || !toD(c[7], u) || !toD(c[8], v) ||
                text < -1 || text > 2 || arrows < -1 || arrows > 2 || centered < -1 || centered > 1 || offset < -1 || offset > 1) return fail(n, "bad dimension display.");
            if (c.size() >= 11 && (!toI(c[9], head) || !toI(c[10], bend) || head < -1 || head >= kDimHeadCount || bend < -1 || bend > kDimBendAngled)) return fail(n, "bad dimension display.");
            if (c.size() == 13 && (!toD(c[11], attachA) || !toD(c[12], attachB))) return fail(n, "bad dimension display.");
            if (k) { k->showText = text; k->showArrows = arrows; k->showCentered = centered; k->showOffset = offset; k->slid = slid != 0; k->offU = u; k->offV = v; k->showHead = head; k->showBend = bend; k->attachA = attachA; k->attachB = attachB; }
        } else if (c[0] == "skdimtol" && c.size() == 8) {
            SkConstraint* k = nullptr;
            int type = -1, decimals = -1, tolDecimals = -1, inner = -1;
            double plus = 0, minus = 0;
            if (!dimLook(c[1], k) || !toI(c[2], type) || !toD(c[3], plus) || !toD(c[4], minus) || !toI(c[5], decimals) || !toI(c[6], tolDecimals) || !toI(c[7], inner) ||
                type < -1 || type > 6 || decimals < -1 || decimals > 6 || tolDecimals < -1 || tolDecimals > 7 || inner < -1 || inner > 1) return fail(n, "bad dimension tolerance.");
            if (k) { k->tolType = type; k->tolPlus = plus; k->tolMinus = minus; k->decimals = decimals; k->tolDecimals = tolDecimals; k->removeInner = inner; }
        } else if (c[0] == "skconpath" && c.size() == 3) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad path length.");
            std::vector<int> path;
            for (size_t i = 0; i < c[2].size();) { size_t j = c[2].find(',', i); if (j == std::string::npos) j = c[2].size(); path.push_back(std::atoi(c[2].substr(i, j - i).c_str())); i = j + 1; }
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.path = path;
        } else if (c[0] == "skconhidden" && c.size() == 2) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad hidden dimension.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.hidden = true;
        } else if (c[0] == "skconhold" && c.size() == 3) {
            int id = 0, end = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], end) || end < 0 || end > 1) return fail(n, "bad dimension end.");
            (void)end; // which end held: no longer kept, the first always is
        } else if (c[0] == "skdimtext" && (c.size() == 5 || c.size() == 6)) { // 6: a second text, from before there was one box
            SkConstraint* k = nullptr;
            int align = 1, upper = 0;
            if (!dimLook(c[1], k) || !toI(c[2], align) || !toI(c[3], upper) || align < 0 || align > 2 || c[4].rfind("a=", 0) != 0 || (c.size() == 6 && c[5].rfind("b=", 0) != 0))
                return fail(n, "bad dimension text.");
            if (k) {
                k->textAlign = align; k->upperCase = upper != 0; k->textAbove = unescapeCell(c[4].substr(2));
                const std::string below = c.size() == 6 ? unescapeCell(c[5].substr(2)) : std::string(); // now rows of the one text
                if (!below.empty()) k->textAbove = (k->textAbove.empty() ? std::string("<DIM>") : k->textAbove) + "\n" + below;
            }
        } else if (c[0] == "skannotfolder" && c.size() == 3) {
            SkConstraint* k = nullptr;
            if (!dimLook(c[1], k)) return fail(n, "bad annotation folder.");
            if (k) k->folder = c[2];
        } else if (c[0] == "skdimname" && c.size() == 3) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad dimension name.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.name = unescapeCell(c[2]);
        } else if (c[0] == "skconannot" && c.size() == 3) {
            int id = 0, state = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], state)) return fail(n, "bad annotation.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.annotation = state == kAnnotHidden ? kAnnotHidden : kAnnotShown;
        } else if (c[0] == "annotation" && c.size() == 3) {
            int state = 0;
            if (p.features.empty() || !toI(c[2], state)) return fail(n, "an annotation line without a feature.");
            p.features.back().annotations[c[1]].annotation = state == kAnnotHidden ? kAnnotHidden : kAnnotShown;
        } else if (c[0] == "skcondriven" && c.size() == 2) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad driven dimension.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.driven = true;
        } else if (c[0] == "skconaxis" && c.size() == 3) {
            int id = 0, axis = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], axis)) return fail(n, "bad symmetry axis.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.axis = axis;
        } else if (c[0] == "skconpair" && c.size() == 5) { // one pair of a Symmetric relation
            int id = 0, a = 0, b = 0, rev = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], a) || !toI(c[3], b) || !toI(c[4], rev)) return fail(n, "bad symmetric pair.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.pairs.push_back({a, b, rev != 0});
        } else if (c[0] == "skinfinite" && c.size() == 2) { // a construction line drawn whole, as an axis
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad infinite line.");
            for (SkEntity& e : p.sketches.back().entities) if (e.id == id) e.infinite = true;
        } else if (c[0] == "skcondiameter" && c.size() == 2) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad diameter dimension.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.diameter = true;
        } else if (c[0] == "skconradius" && c.size() == 2) {
            int id = 0;
            if (p.sketches.empty() || !toI(c[1], id)) return fail(n, "bad radius dimension.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.radius = true;
        } else if (c[0] == "skconrays" && c.size() == 3) {
            int id = 0, rays = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], rays) || rays < 0 || rays > 7) return fail(n, "bad angle rays.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.angleRays = rays;
        } else if (c[0] == "skconarc" && c.size() == 3) {
            int id = 0, cond = 0;
            if (p.sketches.empty() || !toI(c[1], id) || !toI(c[2], cond) || cond < 0 || cond > 2) return fail(n, "bad circle distance.");
            for (SkConstraint& k : p.sketches.back().constraints) if (k.id == id) k.arcCond = cond;
        } else if (c[0] == "planeref" && c.size() == 6) {
            PlaneRef r;
            int type = 0;
            if (p.features.empty() || !toI(c[1], type) || type < 0 || type > (int)PlaneRef::Axis || c[2].empty() || !toD(c[3], r.hint[0]) || !toD(c[4], r.hint[1]) || !toD(c[5], r.hint[2])) return fail(n, "bad plane reference.");
            r.type = (PlaneRef::Type)type;
            r.key = c[2];
            p.features.back().planeRefs.push_back(r);
        } else if (c[0] == "planerel" && c.size() == 5) {
            if (p.features.empty() || p.features.back().planeRefs.empty()) return fail(n, "a plane's relation without a reference.");
            PlaneRef& r = p.features.back().planeRefs.back();
            if (!toI(c[1], r.rel) || r.rel < 0 || r.rel > PlaneRef::Screen || !toD(c[2], r.view[0]) || !toD(c[3], r.view[1]) || !toD(c[4], r.view[2])) return fail(n, "bad plane relation.");
        } else if (c[0] == "skfolder" && c.size() == 2) {
            if (p.sketches.empty()) return fail(n, "a tree folder without a sketch.");
            p.sketches.back().folder = c[1];
        } else if (c[0] == "skafter" && c.size() == 2) {
            if (p.sketches.empty()) return fail(n, "a tree place without a sketch.");
            p.sketches.back().after = c[1];
        } else if (c[0] == "skhidden" && c.size() == 2) {
            if (p.sketches.empty()) return fail(n, "a hidden flag without a sketch.");
            p.sketches.back().hidden = c[1] == "1";
        } else if ((c[0] == "skname" && c.size() == 2) || (c[0] == "skpointname" && c.size() == 3)) { // one branch: MSVC limits how many follow each other
            if (p.sketches.empty()) return fail(n, "a sketch name without a sketch.");
            int id = 0;
            if (c.size() == 2) p.sketches.back().name = c[1];
            else if (!toI(c[1], id)) return fail(n, "bad point name.");
            else p.sketches.back().pointNames[id] = c[2];
        } else if ((c[0] == "sweeppath" || c[0] == "section" || c[0] == "loftguide" || c[0] == "patterntarget" || c[0] == "patternbody" || c[0] == "patternface" || c[0] == "booltarget" || c[0] == "booltool" || c[0] == "deleteroot" || c[0] == "splittarget" || c[0] == "splitface" || c[0] == "splittool" || c[0] == "projectface" || c[0] == "projectonto" || c[0] == "shellface" || c[0] == "cutbody" || c[0] == "region" || c[0] == "draftface") && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a " + c[0] + " line without a feature.");
            Feature& target = p.features.back();
            if (c[0] == "sweeppath") target.path = c[1];
            else if (c[0] == "draftface") target.draftFaces.push_back(c[1]);
            else if (c[0] == "cutbody") target.cutBodies.push_back(c[1]);
            else if (c[0] == "patternbody") target.patternBodies.push_back(c[1]);
            else if (c[0] == "patternface") target.patternFaces.push_back(c[1]);
            else if (c[0] == "booltarget") target.boolTargets.push_back(c[1]);
            else if (c[0] == "booltool") target.boolTools.push_back(c[1]);
            else if (c[0] == "deleteroot") target.deleteRoots.push_back(c[1]);
            else if (c[0] == "splittarget") target.splitTargets.push_back(c[1]);
            else if (c[0] == "splitface") target.splitFaces.push_back(c[1]);
            else if (c[0] == "splittool") target.splitTools.push_back(c[1]);
            else if (c[0] == "projectface") target.projectFaces.push_back(c[1]);
            else if (c[0] == "projectonto") target.projectOnto = c[1];
            else if (c[0] == "shellface") target.shellFaces.push_back(c[1]);
            else if (c[0] == "region") target.regions.push_back(c[1]);
            else (c[0] == "section" ? target.sections : c[0] == "loftguide" ? target.loftGuides : target.patternTargets).push_back(c[1]);
        } else if (c[0] == "surface" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a surface line without a feature.");
            p.features.back().surface = true;
            p.features.back().capEnds = c[1] == "1";
        } else if (c[0] == "surfaceface" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a surface face without a feature.");
            p.features.back().surfaceFaces.push_back(c[1]);
        } else if (c[0] == "surfaceopts" && (c.size() == 6 || c.size() == 7)) { // 7th: keepSurfaces, added later
            Feature* f = p.features.empty() ? nullptr : &p.features.back();
            if (!f || !toD(c[3], f->tolerance) || !toD(c[4], f->thickness) || !toI(c[5], f->thinSide) || f->thinSide < 0 || f->thinSide > 2) return fail(n, "bad surface options.");
            f->makeSolid = c[1] == "1";
            f->mergeFaces = c[2] == "1";
            f->keepSurfaces = c.size() == 7 && c[6] == "1";
        } else if ((c[0] == "patternopts" && c.size() == 6) || ((c[0] == "spread" || c[0] == "pointalong") && c.size() == 3) || (c[0] == "patternpoints" && c.size() == 2)) { // one branch, as for splitway
            Feature* f = p.features.empty() ? nullptr : &p.features.back();
            if (c[0] == "spread") {
                if (!f || !toI(c[1], f->spread) || !toI(c[2], f->spread2) || std::min(f->spread, f->spread2) < 0 || std::max(f->spread, f->spread2) > kStepTotal) return fail(n, "bad pattern spacing.");
                continue;
            }
            if (c[0] == "patternpoints") {
                if (!f || !toI(c[1], f->constructionPoints) || f->constructionPoints < 0 || f->constructionPoints > 2) return fail(n, "bad pattern points.");
                continue;
            }
            if (c[0] == "pointalong") {
                if (!f || !toD(c[2], f->fromDistance)) return fail(n, "bad points along a curve.");
                f->alongCurve = true;
                f->withEnds = c[1] == "1";
                continue;
            }
            if (!f || !toI(c[3], f->fillLayout) || !toD(c[4], f->fillStagger) || !toD(c[5], f->fillMargin)) return fail(n, "bad pattern options.");
            f->patternEqual = c[1] == "1";
            f->patternAlign = c[2] == "1";
        } else if (c[0] == "patterngrid" && c.size() == 7) {
            Feature* f = p.features.empty() ? nullptr : &p.features.back();
            if (!f || !toD(c[2], f->count2) || !toD(c[3], f->spacing2) || !toI(c[5], f->axis2)) return fail(n, "bad pattern settings.");
            f->patternTwo = c[1] == "1";
            f->flip2 = c[4] == "1";
            f->patternEach = c[6] == "1";
        } else if (c[0] == "patterndir2" && c.size() == 6) {
            PlaneRef r;
            int type = 0;
            if (p.features.empty() || !toI(c[1], type) || type < PlaneRef::Point || type > PlaneRef::Axis || !toD(c[3], r.hint[0]) || !toD(c[4], r.hint[1]) || !toD(c[5], r.hint[2])) return fail(n, "bad pattern direction.");
            r.type = (PlaneRef::Type)type;
            r.key = c[2];
            p.features.back().refs2.push_back(r);
        } else if (c[0] == "patternskip" && c.size() == 2) {
            int key = 0;
            if (p.features.empty() || !toI(c[1], key)) return fail(n, "bad pattern instance.");
            p.features.back().patternSkip.push_back(key);
        } else if (c[0] == "tablecolumn" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a table column without a feature.");
            p.features.back().tableColumns.push_back(unescapeCell(c[1]));
        } else if (c[0] == "tablerow" && c.size() % 2 == 1) {
            if (p.features.empty()) return fail(n, "a table row without a feature.");
            std::vector<TableCell> row;
            for (size_t k = 1; k + 1 < c.size(); k += 2) {
                TableCell cell;
                if (!toD(c[k], cell.value)) return fail(n, "bad table cell.");
                cell.expr = unescapeCell(c[k + 1]);
                row.push_back(cell);
            }
            p.features.back().table.push_back(row);
        } else if (c[0] == "moveopts" && c.size() == 5) {
            Feature* f = p.features.empty() ? nullptr : &p.features.back();
            if (!f || !toD(c[1], f->moveScale) || !toD(c[2], f->moveCount) || !toI(c[4], f->movePivot)) return fail(n, "bad move options.");
            f->moveCopy = c[3] == "1";
        } else if (c[0] == "patternaxis" && c.size() == 2) {
            if (p.features.empty() || !toI(c[1], p.features.back().axis)) return fail(n, "bad pattern axis.");
        } else if (c[0] == "segments" && c.size() == 2) {
            if (p.features.empty() || !toD(c[1], p.features.back().segments)) return fail(n, "bad segment count.");
            p.features.back().segments = std::round(p.features.back().segments); // whole strips; older files could hold 3.4
        } else if (c[0] == "extrudeend" && c.size() == 2) {
            if (p.features.empty() || !toI(c[1], p.features.back().endType) || p.features.back().endType < 0 || p.features.back().endType > Feature::EndUpToBody) return fail(n, "bad extrude end.");
        } else if (c[0] == "endoffset" && (c.size() == 2 || c.size() == 3)) { // with a third: the same on the other side
            if (p.features.empty() || !toD(c[1], p.features.back().endOffset)) return fail(n, "bad end offset.");
            p.features.back().mirrorEnd = c.size() == 3 && c[2] == "1";
            withEndOffset.insert(p.features.back().id);
        } else if (c[0] == "extrudefrom" && c.size() == 3) {
            if (p.features.empty() || !toI(c[1], p.features.back().startType) || p.features.back().startType < 0 || p.features.back().startType > Feature::StartOffset ||
                !toD(c[2], p.features.back().fromDistance)) return fail(n, "bad extrude start.");
        } else if (c[0] == "loftcenter" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a centerline without a feature.");
            p.features.back().loftCenter = c[1];
        } else if (c[0] == "loftconnector" && c.size() == 5) {
            int i = 0, curve = 0;
            double at = 0;
            if (p.features.empty() || !toI(c[1], i) || i < 0 || i > 1000 || !toI(c[3], curve) || !toD(c[4], at) || at < 0 || at > 1) return fail(n, "bad loft connector.");
            auto& all = p.features.back().loftConnectors;
            if ((int)all.size() <= i) all.resize(i + 1);
            all[i][c[2]] = {curve, at};
        } else if (c[0] == "loftstart" && c.size() == 3) {
            int point = 0;
            if (p.features.empty() || !toI(c[2], point)) return fail(n, "bad loft start point.");
            p.features.back().loftStarts[c[1]] = point;
        } else if (c[0] == "loftendlength" && c.size() == 4) {
            int i = 0, point = 0;
            double length = 1;
            if (p.features.empty() || !toI(c[1], i) || i < 0 || i > 1 || !toI(c[2], point) || !toD(c[3], length)) return fail(n, "bad loft tangent length.");
            p.features.back().loftEnds[i].lengths[point] = length;
        } else if (c[0] == "loftopts" && (c.size() == 5 || c.size() == 6)) {
            if (c.size() == 6 && (p.features.empty() || !toI(c[5], p.features.back().loftSections) || p.features.back().loftSections < 0 || p.features.back().loftSections > 1000)) return fail(n, "bad loft sections.");
            if (p.features.empty() || !toI(c[1], p.features.back().loftInfluence) || p.features.back().loftInfluence < 0 || p.features.back().loftInfluence > 3) return fail(n, "bad loft options.");
            p.features.back().loftClosed = c[2] == "1"; p.features.back().loftMerge = c[3] == "1"; p.features.back().loftMicro = c[4] == "1";
        } else if (c[0] == "loftend" && (c.size() == 6 || c.size() == 11 || c.size() == 16)) { // its direction: one reference, or two points
            int i = 0, type = 0;
            if (p.features.empty() || !toI(c[1], i) || i < 0 || i > 1000) return fail(n, "bad loft constraint.");
            Feature::LoftEnd& e = p.features.back().loftEnd(i);
            if (!toI(c[2], e.type) || e.type < 0 || e.type > 5 || !toD(c[3], e.length) || !toD(c[4], e.angle)) return fail(n, "bad loft constraint.");
            e.flip = c[5] == "1";
            e.dir.clear();
            for (size_t k = 6; k + 4 < c.size(); k += 5) {
                PlaneRef r;
                if (!toI(c[k], type) || type < 0 || type > (int)PlaneRef::Axis || !toD(c[k + 2], r.hint[0]) || !toD(c[k + 3], r.hint[1]) || !toD(c[k + 4], r.hint[2])) return fail(n, "bad loft direction.");
                r.type = (PlaneRef::Type)type; r.key = c[k + 1];
                e.dir.push_back(r);
            }
        } else if (c[0] == "scopetouched" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a scope without a feature.");
            p.features.back().scopeTouched = c[1] == "1";
        } else if (c[0] == "side2" && c.size() == 7) {
            if (p.features.empty()) return fail(n, "a second side without a feature.");
            Feature& f = p.features.back();
            f.side2 = c[1] == "1"; f.draft2On = c[5] == "1";
            if (!toI(c[2], f.end2Type) || f.end2Type < 0 || f.end2Type > Feature::EndUpToBody || !toD(c[3], f.c2) || !toD(c[4], f.endOffset2) || !toD(c[6], f.draftAngle2)) return fail(n, "bad second side.");
        } else if ((c[0] == "startref" || c[0] == "side2ref" || c[0] == "dirref") && c.size() == 6) {
            PlaneRef r;
            int type = 0;
            if (p.features.empty() || !toI(c[1], type) || type < 0 || type > (int)PlaneRef::Axis || c[2].empty() || !toD(c[3], r.hint[0]) || !toD(c[4], r.hint[1]) || !toD(c[5], r.hint[2])) return fail(n, "bad start reference.");
            r.type = (PlaneRef::Type)type;
            r.key = c[2];
            Feature& f = p.features.back();
            (c[0] == "startref" ? f.startRefs : c[0] == "side2ref" ? f.planeRefs2 : f.dirRefs).push_back(r);
        } else if (c[0] == "extrudedraft" && c.size() == 3) {
            if (p.features.empty() || !toD(c[2], p.features.back().draftAngle)) return fail(n, "bad extrude draft.");
            p.features.back().draftOn = c[1] == "1";
        } else if ((c[0] == "flipnormal" || c[0] == "measures") && c.size() == 2) { // one branch, as for splitway
            if (c[0] == "measures") {
                if (p.features.empty() || !toI(c[1], p.features.back().measure) || p.features.back().measure < 0 || p.features.back().measure > Feature::MeasureVolume) return fail(n, "bad measurement.");
                continue;
            }
            if (p.features.empty()) return fail(n, "a reversed normal without a feature.");
            p.features.back().flipNormal = c[1] == "1";
        } else if (c[0] == "otherside" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a tangent side without a feature.");
            p.features.back().otherSide = c[1] == "1";
        } else if ((c[0] == "thin" && c.size() >= 3 && c.size() <= 5) || (c[0] == "thinmake" && c.size() == 2)) { // one branch: MSVC allows only so many in a chain
            if (p.features.empty()) return fail(n, "a thin wall without a feature.");
            Feature& f = p.features.back();
            if (c[0] == "thinmake") {
                if (!toI(c[1], f.thinMake) || f.thinMake < 1 || f.thinMake > 15) return fail(n, "bad thickness outputs.");
                continue;
            }
            f.thin = true;
            if (!toD(c[1], f.thickness) || !toI(c[2], f.thinSide) || f.thinSide < 0 || f.thinSide > 3 || (c.size() == 5 && !toD(c[4], f.thickness2))) return fail(n, "bad thin wall.");
            if (c.size() >= 4 && (!toI(c[3], f.thinCorner) || f.thinCorner < 0 || f.thinCorner > 2)) return fail(n, "bad thin wall corners.");
        } else if (c[0] == "fname" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a feature name without a feature.");
            p.features.back().name = c[1];
        } else if (c[0] == "folder" && (c.size() == 2 || c.size() == 3)) { // id, then its own name when it has one
            p.folders.push_back({c[1], c.size() == 3 ? c[2] : std::string()});
        } else if (c[0] == "folderparent" && c.size() == 3) { // after the folder lines
            for (TreeFolder& t : p.folders) if (t.id == c[1]) t.parent = c[2];
        } else if (c[0] == "ffolder" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a folder without a feature.");
            p.features.back().folder = c[1];
        } else if (c[0] == "fmaterial" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a material without a feature.");
            p.features.back().material = c[1];
        } else if (c[0] == "skref" && (c.size() == 4 || c.size() == 5)) {
            SkRef r;
            r.key = c[1];
            if (p.sketches.empty() || r.key.empty() || !toI(c[2], r.point) || !toI(c[3], r.entity) || (c.size() == 5 && !toI(c[4], r.level))) return fail(n, "bad sketch reference.");
            p.sketches.back().refs.push_back(r);
        } else if (c[0] == "profile" && c.size() == 3) {
            if (p.features.empty() || !toI(c[2], p.features.back().axis)) return fail(n, "bad profile.");
            p.features.back().sketch = c[1];
        } else if (c[0] == "expr" && c.size() == 3) {
            if (p.features.empty()) return fail(n, "expression without a feature.");
            p.features.back().exprs[c[1]] = c[2];
        } else if (c[0] == "hiddenplane" && c.size() == 2) {
            p.hiddenPlanes.push_back(c[1]);
        } else if (c[0] == "hiddenroot" && c.size() == 2) {
            p.hiddenRoots.insert(c[1]);
        } else if (c[0] == "defaultmaterial" && c.size() == 2) {
            p.defaultMaterial = c[1];
        } else if (c[0] == "shellopts" && c.size() == 3) {
            if (p.features.empty() || !toD(c[1], p.features.back().thickness)) return fail(n, "bad shell options.");
            p.features.back().shellOutward = c[2] == "1";
        } else if (c[0] == "compfile" && c.size() == 3) {
            if (p.features.empty()) return fail(n, "a component's file without a feature.");
            p.features.back().file = c[1];
            p.features.back().fixed = c[2] == "1";
        } else if (c[0] == "mateface" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a mate's face without a feature.");
            p.features.back().mateFaces.push_back(c[1]);
        } else if (c[0] == "mate" && c.size() == 2) {
            if (p.features.empty() || !toI(c[1], p.features.back().mateType)) return fail(n, "bad mate.");
        } else if (c[0] == "assembly" && c.size() == 2) {
            p.assembly = c[1] == "1";
        } else if (c[0] == "context" && c.size() == 3) {
            p.contextFile = c[1];
            p.contextComponent = c[2];
        } else if (c[0] == "suppressed" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a suppressed line without a feature.");
            p.features.back().suppressed = c[1] == "1";
        } else if (c[0] == "bakeonly" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a bakeonly line without a feature.");
            p.features.back().bakeOnly = c[1] == "1";
        } else if (c[0] == "splittype" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a splittype line without a feature.");
            const int type = std::atoi(c[1].c_str());
            if (type < Feature::kSplitProjection || type > Feature::kSplitIntersection) return fail(n, "unknown split line type " + c[1] + ".");
            p.features.back().splitType = type;
        } else if ((c[0] == "splitway" && c.size() == 2) || (c[0] == "splitopts" && c.size() == 3) || (c[0] == "patch" && c.size() == 6) || (c[0] == "patchedge" && c.size() == 4)) { // one branch: the compiler's limit on else-ifs is reached
            if (p.features.empty()) return fail(n, "a " + c[0] + " line without a feature.");
            if (c[0] == "patch") {
                Feature& f = p.features.back();
                if (!toI(c[1], f.contact) || !toI(c[2], f.contact2) || !toD(c[3], f.pull1) || !toD(c[4], f.pull2) || f.contact < 0 || f.contact > 3 || f.contact2 < 0 || f.contact2 > 3) return fail(n, "bad fill or blend surface settings.");
                f.flipNormal = c[5] == "1";
                continue;
            }
            if (c[0] == "patchedge") {
                Feature::PatchEdge e;
                if (!toI(c[2], e.contact) || e.contact < -1 || e.contact > 3) return fail(n, "bad contact of an edge.");
                e.other = c[3] == "1";
                p.features.back().patchEdges[c[1]] = e;
                continue;
            }
            if (c[0] == "splitopts") {
                p.features.back().keepSurfaces = c[1] == "1";
                p.features.back().splitUseTools = c[2] == "1";
                continue;
            }
            const int way = std::atoi(c[1].c_str());
            if (way < Feature::kSplitForward || way > Feature::kSplitBoth) return fail(n, "unknown split line way " + c[1] + ".");
            p.features.back().splitWay = way;
        } else if (c[0] == "deletemode" && c.size() == 2) {
            if (p.features.empty()) return fail(n, "a deletemode line without a feature.");
            const int mode = std::atoi(c[1].c_str());
            if (mode < Feature::kDeleteOpen || mode > Feature::kDeletePatch) return fail(n, "unknown delete face mode " + c[1] + ".");
            p.features.back().deleteMode = mode;
        } else if (c[0] == "boolopts" && c.size() == 3) {
            if (p.features.empty()) return fail(n, "a boolopts line without a feature.");
            const int op = std::atoi(c[1].c_str());
            if (op < Feature::kBoolCombine || op > Feature::kBoolExclude) return fail(n, "unknown boolean operation " + c[1] + ".");
            p.features.back().boolOp = op;
            p.features.back().keepTools = c[2] == "1";
        } else if (c[0] == "color" && c.size() == 3) {
            char* end = nullptr;
            const unsigned long rgba = std::strtoul(c[2].c_str(), &end, 10);
            if (!end || *end) return fail(n, "a color must be a number.");
            p.colors[c[1]] = (unsigned)rgba;
        } else if (c[0] == "colorvar" && (c.size() == 3 || c.size() == 5)) {
            char* end = nullptr;
            const unsigned long rgba = std::strtoul(c[2].c_str(), &end, 10);
            if (!end || *end || c[1].empty()) return fail(n, "a color variable needs a name and a number.");
            p.colorVars.push_back({c[1], (unsigned)rgba, c.size() == 5 ? c[3] : std::string(), c.size() == 5 ? c[4] : std::string()});
        } else if (c[0] == "colorlink" && c.size() == 3) {
            p.colorLinks[c[1]] = c[2];
        } else if (c[0] == "planesize" && c.size() == 6) {
            Part::PlaneBounds b;
            if (!toD(c[2], b.u0) || !toD(c[3], b.u1) || !toD(c[4], b.v0) || !toD(c[5], b.v1)) return fail(n, "bad plane size.");
            p.planeBounds[c[1]] = b;
        } else if (c[0] == "rollback" && c.size() == 2) {
            if (!toI(c[1], p.rollback)) return fail(n, "bad rollback position.");
        } else if (c[0] == "scale" && c.size() == 2) {
            if (!toD(c[1], p.scale)) return fail(n, "bad scale.");
        } else if (c[0] == "pxPerMeter" && c.size() == 2) {
            if (!toD(c[1], p.pxPerMeter) || p.pxPerMeter <= 0) return fail(n, "bad density.");
        } else if (c[0] == "padding" && c.size() == 2) {
            if (!toI(c[1], p.paddingPx) || p.paddingPx < 0) return fail(n, "bad padding.");
        } else if (c[0] == "counter" && c.size() == 3) {
            int v;
            if (!toI(c[2], v)) return fail(n, "bad counter.");
            p.idCounters[c[1]] = v;
        } else if (c[0] == "edgemode" && c.size() == 3) {
            if (c[2] != "noseam" && c[2] != "seam") return fail(n, "unknown edge mode.");
            p.edgeModes[c[1]] = c[2] == "noseam" ? EdgeMode::NoSeam : EdgeMode::Seam;
        } else if (c[0] == "feature" && c.size() == 15) {
            Feature f;
            f.id = c[1];
            if (f.id.empty()) return fail(n, "feature without an id.");
            if (!kindFrom(c[2], f.kind)) {
                if (c[2] == "box" || c[2] == "cylinder" || c[2] == "cone" || c[2] == "sphere" || c[2] == "torus")
                    return fail(n, "it uses a " + c[2] + " feature, and Argon no longer has primitives: parts are modeled from sketches.");
                return fail(n, "unknown shape " + c[2] + ".");
            }
            if (!opFrom(c[3], f.op)) return fail(n, "unknown boolean " + c[3] + ".");
            double* d[] = {&f.x, &f.y, &f.z, &f.a, &f.b, &f.c, &f.tiltDeg};
            for (int i = 0; i < 7; ++i) if (!toD(c[4 + i], *d[i])) return fail(n, "bad number in " + f.id + ".");
            int expl = 0;
            if (!toI(c[11], f.sides) || f.sides < 3 || !toI(c[12], expl) || !toD(c[13], f.seamDeg) || !toD(c[14], f.radius))
                return fail(n, "bad setting in " + f.id + ".");
            f.sidesExplicit = expl != 0;
            if (f.kind == Kind::SketchPattern) f.constructionPoints = 2; // until its patternpoints line says otherwise
            if (findFeature(p, f.id)) return fail(n, "duplicate feature " + f.id + ".");
            p.features.push_back(f);
        } else if (c[0] == "seam" && c.size() == 2) {
            double v;
            if (p.features.empty() || !toD(c[1], v)) return fail(n, "bad seam.");
            p.features.back().extraSeamsDeg.push_back(v);
        } else if (c[0] == "edge" && c.size() == 3) {
            if (p.features.empty()) return fail(n, "edge without a feature.");
            p.features.back().edges.push_back({c[1], c[2]});
        } else {
            return fail(n, "unrecognized line.");
        }
    }
    if (!header) return fail(1, "the file is empty.");
    if (!underscores) { // see serializeProject: they stand for the spaces that were typed
        auto spaced = [](std::string& name) { std::replace(name.begin(), name.end(), '_', ' '); };
        auto key = [&](std::string& k) { if (k.rfind(kNamedPointPrefix, 0) == 0) spaced(k); };
        for (Feature& f : p.features) { spaced(f.name); eachPointRef(f, [&](PlaneRef& r) { key(r.key); }); }
        for (Sketch& s : p.sketches) { spaced(s.name); for (auto& [id, name] : s.pointNames) spaced(name); for (SkRef& r : s.refs) key(r.key); }
    }
    for (Sketch& s : p.sketches) { skUpgradeSketch(s); skDetachRefPoints(s); } // older files' relations in today's form first
    // Before the offset was its own field, Up to a reference kept it in the depth, and took faces and planes as well as
    // points: those are Up to surface now.
    for (Feature& f : p.features) {
        if (f.endType != Feature::EndReference || withEndOffset.count(f.id)) continue;
        f.endOffset = f.c;
        f.c = 1;
        if (auto it = f.exprs.find("depth"); it != f.exprs.end()) { f.exprs["endoffset"] = it->second; f.exprs.erase(it); }
        if (!f.planeRefs.empty() && f.planeRefs[0].type != PlaneRef::Point) f.endType = Feature::EndUpToSurface;
    }
    tidyFolders(p);
    // Older files gave every configuration its own value of every variable. A variable some configuration gives
    // another value becomes, in each configuration, a variable of its own of that name and value, so each computes
    // what it did; the others are global.
    if (!oldConfigValues.empty() && findConfig(p, p.activeConfig)) {
        for (Variable& v : p.variables) {
            bool differs = false;
            for (const auto& [config, values] : oldConfigValues)
                if (auto it = values.find(v.name); config != p.activeConfig && it != values.end() && it->second != v.expr) differs = true;
            if (!differs) continue;
            v.config = p.activeConfig;
            for (Configuration& c : p.configs) {
                if (c.name == p.activeConfig) continue;
                Variable own = v;
                own.config = c.name;
                if (auto values = oldConfigValues.find(c.name); values != oldConfigValues.end())
                    if (auto it = values->second.find(v.name); it != values->second.end()) own.expr = it->second;
                c.vars.push_back(own);
            }
        }
    }
    applyColorVars(p);
    out = std::move(p);
    return true;
}

Part::ColorVar* findColorVar(Part& part, const std::string& name) {
    for (Part::ColorVar& v : part.colorVars) if (v.name == name) return &v;
    return nullptr;
}
unsigned colorAt(const Part& part, const std::string& key) {
    if (key.rfind("node:", 0) == 0) { unsigned c = 0; return shaderColorAt(part, key, c) ? c : 0; }
    if (key.rfind("material:", 0) == 0) {
        const Material* m = findMaterial(part, key.substr(9));
        if (!m) return 0;
        auto byte = [](double x) { return (unsigned)std::lround(std::clamp(x, 0.0, 1.0) * 255); };
        return byte(m->color[0]) | byte(m->color[1]) << 8 | byte(m->color[2]) << 16 | 0xFF000000u;
    }
    const auto it = part.colors.find(key);
    return it == part.colors.end() ? 0 : it->second;
}
void setColorAt(Part& part, const std::string& key, unsigned rgba) {
    if (key.rfind("node:", 0) == 0) { setShaderColorAt(part, key, rgba); return; }
    if (key.rfind("material:", 0) == 0) {
        for (Material& m : part.materials)
            if (m.name == key.substr(9)) for (int k = 0; k < 3; ++k) m.color[k] = std::round(((rgba >> (8 * k)) & 255) / 255.0 * 1000) / 1000; // three decimals, as the file keeps them
        return;
    }
    part.colors[key] = rgba;
}
bool applyColorVars(Part& part) {
    bool materials = false;
    for (auto it = part.colorLinks.begin(); it != part.colorLinks.end();) {
        const Part::ColorVar* v = findColorVar(part, it->second);
        // Materials and their nodes' colors: gone with them, and only the color follows (a material's opacity is its
        // own Transparency; node colors have none).
        const bool isNode = it->first.rfind("node:", 0) == 0, isMaterial = isNode || it->first.rfind("material:", 0) == 0;
        unsigned nodeColor = 0;
        if (!v || (isNode ? !shaderColorAt(part, it->first, nodeColor) : isMaterial && !findMaterial(part, it->first.substr(9)))) { it = part.colorLinks.erase(it); continue; }
        if ((colorAt(part, it->first) ^ v->rgba) & (isMaterial ? 0x00FFFFFFu : 0xFFFFFFFFu)) { setColorAt(part, it->first, v->rgba); materials = materials || isMaterial; }
        ++it;
    }
    return materials;
}
bool saveProject(const Part& part, const std::string& path, std::string* error) {
    // Written beside the target first, so a failed save can't damage the existing file.
    namespace fs = std::filesystem;
    std::string tmp = path + ".tmp";
    {
        std::ofstream f(tmp, std::ios::binary | std::ios::trunc);
        std::string text = serializeProject(part);
        f.write(text.data(), (std::streamsize)text.size());
        f.flush();
        if (!f) { if (error) *error = "Could not write " + tmp; return false; }
    }
    std::error_code ec;
    fs::rename(tmp, path, ec);
    if (ec) {
        fs::remove(tmp, ec);
        if (error) *error = "Could not replace " + path;
        return false;
    }
    return true;
}

bool loadProject(const std::string& path, Part& out, std::string* error) {
    std::ifstream f(path, std::ios::binary);
    if (!f) { if (error) *error = "Could not open " + path; return false; }
    std::ostringstream s;
    s << f.rdbuf();
    return parseProject(s.str(), out, error);
}

} // namespace anvil
