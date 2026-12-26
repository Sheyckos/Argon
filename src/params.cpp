// Variables and expressions. Everything numeric goes through one resolver, so a variable reaches
// shapes, blends, sketch dimensions and part settings the same way.
#include "model.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <functional>
#include <map>
#include <set>
#include <sstream>
#include <tuple>

namespace anvil {
namespace {
const double kPi = 3.14159265358979323846;
using Lookup = std::function<bool(const std::string&, double&, std::string&)>;

bool identStart(char c) { return std::isalpha((unsigned char)c) || c == '_'; }
bool identChar(char c) { return std::isalnum((unsigned char)c) || c == '_' || c == '.'; }

struct Parser {
    const std::string& s;
    const Lookup& lookup;
    size_t i = 0;
    std::string error;
    int idle = 0; // inside the branch an if doesn't take: read, but nothing in it is looked up or can go wrong

    void skip() { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; }
    bool fail(const std::string& why) { if (error.empty()) error = why; return false; }

    // A sum, or two compared: 1 when it's so, else 0. Values a rounding error apart are equal, whichever sign is used.
    bool compare(double& out) {
        if (!sum(out)) return false;
        skip();
        const std::string two = s.substr(std::min(i, s.size()), 2);
        std::string op;
        for (const char* sign : {"<=", ">=", "<>", "!=", "==", "<", ">", "="}) if (op.empty() && two.rfind(sign, 0) == 0) op = sign;
        if (op.empty()) return true;
        i += op.size();
        double r;
        if (!sum(r)) return false;
        const bool same = std::abs(out - r) <= 1e-9 * std::max({1.0, std::abs(out), std::abs(r)});
        out = op == "<" ? !same && out < r : op == ">" ? !same && out > r : op == "<=" ? same || out < r : op == ">=" ? same || out > r : op == "<>" || op == "!=" ? !same : same;
        return true;
    }

    bool sum(double& out) {
        if (!product(out)) return false;
        for (;;) {
            skip();
            if (i >= s.size() || (s[i] != '+' && s[i] != '-')) return true;
            char op = s[i++];
            double r;
            if (!product(r)) return false;
            out = op == '+' ? out + r : out - r;
        }
    }
    bool product(double& out) {
        if (!unary(out)) return false;
        for (;;) {
            skip();
            if (i >= s.size() || (s[i] != '*' && s[i] != '/')) return true;
            char op = s[i++];
            double r;
            if (!unary(r)) return false;
            if (op == '/' && r == 0 && !idle) return fail("division by zero");
            out = op == '*' ? out * r : out / r;
        }
    }
    bool unary(double& out) {
        skip();
        if (i < s.size() && (s[i] == '-' || s[i] == '+')) {
            char op = s[i++];
            if (!unary(out)) return false;
            if (op == '-') out = -out;
            return true;
        }
        return power(out);
    }
    bool power(double& out) {
        if (!atom(out)) return false;
        skip();
        if (i < s.size() && s[i] == '^') { // binds to the right, so 2^3^2 is 2^9
            ++i;
            double r;
            if (!unary(r)) return false;
            out = std::pow(out, r);
        }
        return true;
    }
    bool atom(double& out) {
        skip();
        if (i >= s.size()) return fail("the expression ends too early");
        if (s[i] == '(') {
            ++i;
            if (!compare(out)) return false;
            skip();
            if (i >= s.size() || s[i] != ')') return fail("missing )");
            ++i;
            return true;
        }
        if (std::isdigit((unsigned char)s[i]) || s[i] == '.') {
            const char* begin = s.c_str() + i;
            char* end = nullptr;
            out = std::strtod(begin, &end);
            if (end == begin) return fail("bad number");
            i += end - begin;
            return unitAfter(out);
        }
        size_t start = i;
        if (const size_t end = cellRefAt(s, i); end != i) i = end; // a table's cell, with its $ signs
        else if (!identStart(s[i])) return fail(std::string("unexpected '") + s[i] + "'");
        else while (i < s.size() && identChar(s[i])) ++i;
        std::string name = s.substr(start, i - start);
        skip();
        if (i < s.size() && s[i] == '(') return call(name, out);
        if (name == "pi") { out = kPi; return true; }
        if (idle) { out = 1; return true; }
        std::string why;
        if (!lookup(name, out, why)) return fail(why);
        return true;
    }
    // A unit written after a number, in any case (3cm, 3CM, 3 Cm): lengths become the part's own unit (part.scale is
    // meters per unit, so mm parts by default), degrees stay and radians turn into degrees. Only a known unit counts,
    // and nothing else can follow a number there, so a variable named like a unit still works elsewhere.
    bool unitAfter(double& out) {
        size_t j = i;
        while (j < s.size() && s[j] == ' ') ++j;
        size_t k = j;
        while (k < s.size() && (std::isalpha((unsigned char)s[k]) || (unsigned char)s[k] == 0xC2 || (unsigned char)s[k] == 0xB5 || (unsigned char)s[k] == 0xB0)) ++k;
        if (k == j || (k < s.size() && (identChar(s[k]) || s[k] == '('))) return true;
        std::string u = s.substr(j, k - j);
        for (char& c : u) c = (char)std::tolower((unsigned char)c);
        double meters = 0, angle = 0;
        if (u == "mm") meters = 1e-3;
        else if (u == "cm") meters = 1e-2;
        else if (u == "dm") meters = 1e-1;
        else if (u == "m") meters = 1;
        else if (u == "km") meters = 1e3;
        else if (u == "um" || u == "\xC2\xB5m") meters = 1e-6;
        else if (u == "in" || u == "inch") meters = 0.0254;
        else if (u == "ft") meters = 0.3048;
        else if (u == "deg" || u == "degree" || u == "degrees" || u == "\xC2\xB0") angle = 1;
        else if (u == "rad" || u == "radian" || u == "radians") angle = 180 / kPi;
        else return true; // not a unit: whatever follows is an error, as before
        i = k;
        if (angle) { out *= angle; return true; }
        double scale = 0;
        std::string why;
        if (!lookup("part.scale", scale, why) || scale <= 0) return fail("units need the part's scale");
        out *= meters / scale;
        return true;
    }
    bool separator() { skip(); if (i < s.size() && (s[i] == ',' || s[i] == ';')) { ++i; return true; } return false; } // ; as in a French Excel
    // if(condition, then, else): only the branch it takes is worked out, so the other may divide by zero or go in a circle.
    bool choose(double& out) {
        double condition = 0, yes = 0, no = 0;
        if (!compare(condition)) return false;
        const bool taken = condition != 0;
        if (!separator()) return fail("if takes three values: if(condition, then, else)");
        if (!taken) ++idle;
        const bool first = compare(yes);
        if (!taken) --idle;
        if (!first) return false;
        if (!separator()) return fail("if takes three values: if(condition, then, else)");
        if (taken) ++idle;
        const bool second = compare(no);
        if (taken) --idle;
        if (!second) return false;
        skip();
        if (i >= s.size() || s[i] != ')') return fail("missing ) after if");
        ++i;
        out = taken ? yes : no;
        return true;
    }
    // A1:B5 among a function's values: each of those cells. took: there was one.
    bool range(std::vector<double>& args, bool& took) {
        skip();
        CellRef a, b;
        size_t end = cellRefAt(s, i, &a);
        took = false;
        if (end == i) return true;
        while (end < s.size() && s[end] == ' ') ++end;
        if (end >= s.size() || s[end] != ':') return true;
        for (++end; end < s.size() && s[end] == ' ';) ++end;
        const size_t last = cellRefAt(s, end, &b);
        if (last == end) return fail("a range goes from one cell to another, like A1:A5");
        took = true;
        i = last;
        if (idle) { args.push_back(1); return true; }
        for (int row = std::min(a.row, b.row); row <= std::max(a.row, b.row); ++row)
            for (int col = std::min(a.col, b.col); col <= std::max(a.col, b.col); ++col) {
                CellRef one; one.row = row; one.col = col; one.fixRow = one.fixCol = true; // $: the cell, even beside a variable of that name
                double v = 0;
                std::string why;
                if (!lookup(cellName(one), v, why)) return fail(why);
                args.push_back(v);
            }
        return true;
    }
    bool call(const std::string& typed, double& out) {
        std::string name = typed; // SUM is sum
        for (char& c : name) c = (char)std::tolower((unsigned char)c);
        ++i;
        if (name == "if") return choose(out);
        std::vector<double> args;
        skip();
        if (i < s.size() && s[i] == ')') ++i;
        else for (;;) {
            bool took = false;
            if (!range(args, took)) return false;
            if (!took) {
                double a;
                if (!compare(a)) return false;
                args.push_back(a);
            }
            if (separator()) continue;
            if (i < s.size() && s[i] == ')') { ++i; break; }
            return fail("missing ) after " + name);
        }
        if (idle) { // still told when the name or the count of values is wrong
            const int was = idle;
            idle = 0;
            double unused = 0;
            const bool known = apply(name, std::vector<double>(args.size(), 2.0), unused); // 2 suits every function
            idle = was;
            out = 1;
            return known;
        }
        return apply(name, args, out);
    }
    bool apply(const std::string& name, const std::vector<double>& args, double& out) {
        const double d2r = kPi / 180;
        auto one = [&](double v) { if (args.size() != 1) return fail(name + " takes one value"); out = v; return true; };
        double a = args.empty() ? 0 : args[0];
        if (name == "sin") return one(std::sin(a * d2r));
        if (name == "cos") return one(std::cos(a * d2r));
        if (name == "tan") return one(std::tan(a * d2r));
        if (name == "asin") return one(std::asin(a) / d2r);
        if (name == "acos") return one(std::acos(a) / d2r);
        if (name == "atan") return one(std::atan(a) / d2r);
        if (name == "sqrt") { if (a < 0) return fail("square root of a negative number"); return one(std::sqrt(a)); }
        if (name == "abs") return one(std::abs(a));
        if (name == "floor") return one(std::floor(a));
        if (name == "ceil") return one(std::ceil(a));
        if (name == "round") return one(std::round(a));
        if (name == "pow") { if (args.size() != 2) return fail("pow takes two values"); out = std::pow(args[0], args[1]); return true; }
        if (name == "min" || name == "max") {
            if (args.empty()) return fail(name + " needs values");
            out = name == "min" ? *std::min_element(args.begin(), args.end()) : *std::max_element(args.begin(), args.end());
            return true;
        }
        // These came later, so they aren't reserved: a part may already have a variable called log or sum, and a function
        // is told from it by its bracket.
        auto two = [&](const char* how) { return args.size() == 2 || fail(name + " takes two values: " + how); };
        if (name == "mod") { // as in Excel: the sign of what it's divided by
            if (!two("mod(value, divided by)")) return false;
            if (args[1] == 0) return fail("division by zero in mod");
            const double q = args[0] / args[1], whole = std::round(q);
            out = std::abs(q - whole) <= 1e-9 * std::max(1.0, std::abs(q)) ? 0 : args[0] - args[1] * std::floor(q); // 0.3 by 0.1 leaves nothing
            return true;
        }
        if (name == "atan2") { if (!two("atan2(y, x)")) return false; out = std::atan2(args[0], args[1]) / d2r; return true; }
        if (name == "exp") return one(std::exp(a));
        if (name == "sign") return one((a > 0) - (a < 0));
        if (name == "ln" || name == "log" || name == "log10") {
            for (double v : args) if (v <= 0) return fail(name + " needs a value above 0");
            if (name == "log" && args.size() == 2) { // log(value, base)
                if (args[1] == 1) return fail("log can't have 1 as its base");
                out = std::log(args[0]) / std::log(args[1]);
                return true;
            }
            return one(args.empty() ? 0 : name == "ln" ? std::log(a) : std::log10(a));
        }
        if (name == "not") return one(a == 0);
        if (name == "and" || name == "or") {
            if (args.empty()) return fail(name + " needs values");
            const auto yes = std::count_if(args.begin(), args.end(), [](double v) { return v != 0; });
            out = name == "and" ? yes == (long long)args.size() : yes > 0;
            return true;
        }
        if (name == "count") { out = (double)args.size(); return true; }
        if (name == "sum" || name == "average") {
            if (args.empty()) return fail(name + " needs values");
            out = 0;
            for (double v : args) out += v;
            if (name == "average") out /= (double)args.size();
            return true;
        }
        return fail("unknown function " + name);
    }
};

bool evaluate(const std::string& text, const Lookup& lookup, double& out, std::string& error) {
    Parser p{text, lookup};
    if (!p.compare(out)) { error = p.error; return false; }
    p.skip();
    if (p.i != text.size()) { error = std::string("unexpected '") + text[p.i] + "'"; return false; }
    if (!std::isfinite(out)) { error = "the result isn't a finite number"; return false; }
    return true;
}

// Resolves names on demand and in any order; a chain that loops back on itself is reported.
thread_local const Measured* t_measured = nullptr; // useMeasured
thread_local std::string t_awaited;                // the measurement without a value that the last formula to fail asked for

struct Resolver {
    const Part& part;
    std::map<std::string, double> cache;
    std::vector<std::string> stack;

    bool expression(const std::string& text, double& out, std::string& why) {
        Lookup lookup = [this](const std::string& name, double& v, std::string& e) { return get(name, v, e); };
        return evaluate(text, lookup, out, why);
    }
    bool driven(const std::string& key, const std::string& text, double& out, std::string& why) {
        auto hit = cache.find(key);
        if (hit != cache.end()) { out = hit->second; return true; }
        if (std::find(stack.begin(), stack.end(), key) != stack.end()) {
            why = "circular reference through " + key;
            return false;
        }
        stack.push_back(key);
        bool ok = expression(text, out, why);
        stack.pop_back();
        if (ok) cache[key] = out;
        return ok;
    }
    bool measurement(const std::string& id, double& out, std::string& why) {
        if (t_measured) if (auto hit = t_measured->values.find(id); hit != t_measured->values.end()) { out = hit->second; return true; }
        t_awaited = id;
        const auto lost = t_measured ? t_measured->missing.find(id) : std::map<std::string, std::string>::const_iterator();
        why = id + (t_measured && lost != t_measured->missing.end() ? " has no value: " + lost->second : std::string(" hasn't been measured yet"));
        return false;
    }
    bool get(const std::string& name, double& out, std::string& why) {
        size_t dot = name.find('.');
        if (name.find('$') != std::string::npos) { why = "cells like " + name + " only mean something in a pattern's table"; return false; }
        if (dot == std::string::npos) {
            for (const Variable& v : part.variables)
                if (v.name == name) return driven(name, v.expr, out, why);
            for (const Feature& f : part.features) if (f.kind == Kind::Measure && f.id == name) return measurement(name, out, why);
            why = "unknown name " + name;
            return false;
        }
        std::string owner = name.substr(0, dot), field = name.substr(dot + 1);
        if (owner == "part") {
            auto e = part.exprs.find(field);
            if (e != part.exprs.end()) return driven(name, e->second, out, why);
            if (field == "scale") { out = part.scale; return true; }
            if (field == "pxPerMeter") { out = part.pxPerMeter; return true; }
            why = "unknown name " + name;
            return false;
        }
        for (const Feature& f : part.features) {
            if (f.id != owner) continue;
            if (f.kind == Kind::Measure && field == "value") return measurement(owner, out, why);
            auto e = f.exprs.find(field);
            if (e != f.exprs.end()) return driven(name, e->second, out, why);
            if (field == "sides") { out = f.sides; return true; }
            double* v = featureField(const_cast<Feature&>(f), field);
            if (!v) { why = "unknown name " + name; return false; }
            out = *v;
            return true;
        }
        for (const Sketch& s : part.sketches) {
            if (s.id != owner) continue;
            if (field == "offset") {
                if (!s.offsetExpr.empty()) return driven(name, s.offsetExpr, out, why);
                out = s.offset;
                return true;
            }
            if (field.size() > 1 && field[0] == 'd')
                for (const SkConstraint& c : s.constraints)
                    if (field == "d" + std::to_string(c.id)) {
                        if (!c.expr.empty()) return driven(name, c.expr, out, why);
                        out = c.value;
                        return true;
                    }
        }
        why = "unknown name " + name;
        return false;
    }
};

// A pattern table's cells, each worked out once whatever order they refer to each other in. A name is i, else a
// variable, else a cell; $ signs always mean the cell.
struct TableResolver {
    Resolver& names;
    const TableRows& rows;
    std::map<std::pair<int, int>, double> cache;
    std::set<std::pair<int, int>> open; // being worked out: coming back to one is a circle

    bool cell(int row, int col, double& out, std::string& why) {
        CellRef at; at.row = row; at.col = col;
        if (row < 0 || row >= (int)rows.size() || col < 0 || col >= (int)rows[row].size()) { why = "the table has no cell " + cellName(at); return false; }
        const TableCell& c = rows[row][col];
        if (c.expr.empty()) { out = c.value; return true; }
        if (auto hit = cache.find({row, col}); hit != cache.end()) { out = hit->second; return true; }
        if (open.count({row, col})) { why = "circular reference through cell " + cellName(at); return false; }
        if (open.size() >= 100) { why = "too many cells in a row refer to one below them"; return false; } // the stack is small on a build's thread
        open.insert({row, col});
        const bool ok = evaluate(c.expr, [&](const std::string& name, double& v, std::string& e) { return look(name, row, v, e); }, out, why);
        open.erase({row, col});
        if (ok) cache[{row, col}] = out;
        return ok;
    }
    bool look(const std::string& name, int row, double& out, std::string& why) {
        if (name == "i") { out = row + 1; return true; }
        CellRef ref;
        const bool isCell = cellRefAt(name, 0, &ref) == name.size();
        if (!isCell || (name.find('$') == std::string::npos && variableNamed(names.part, name))) return names.get(name, out, why);
        return cell(ref.row, ref.col, out, why);
    }
    // Every cell from the top, so a column filled down never goes deep. bad: told of each that doesn't work.
    void all(const std::function<void(int row, int col, double value)>& good, const std::function<bool(int row, int col, const std::string& why)>& bad) {
        for (int r = 0; r < (int)rows.size(); ++r)
            for (int c = 0; c < (int)rows[r].size(); ++c) {
                if (rows[r][c].expr.empty()) continue;
                double v = 0;
                std::string why;
                if (cell(r, c, v, why)) { if (good) good(r, c, v); }
                else if (bad && !bad(r, c, why)) return;
            }
    }
};

// Applies fn to each identifier token in an expression, leaving everything else as it was. The letters of a cell with a
// $ sign, and the ends of a range, are no names.
std::string mapTokens(const std::string& text, const std::function<std::string(const std::string&)>& fn) {
    std::string out;
    for (size_t i = 0; i < text.size();) {
        if (identStart(text[i]) && (i == 0 || !identChar(text[i - 1]))) {
            size_t j = i;
            while (j < text.size() && identChar(text[j])) ++j;
            const size_t before = i ? text.find_last_not_of(' ', i - 1) : std::string::npos, after = text.find_first_not_of(' ', j);
            const bool cell = (i > 0 && text[i - 1] == '$') || (j < text.size() && text[j] == '$') || (before != std::string::npos && text[before] == ':') || (after != std::string::npos && text[after] == ':');
            if (cell) { out += text.substr(i, j - i); i = j; continue; }
            out += fn(text.substr(i, j - i));
            i = j;
        } else out += text[i++];
    }
    return out;
}

template <class Fn> void forEachExpression(Part& p, Fn fn) {
    for (Variable& v : p.variables) fn(v.expr);
    for (Configuration& c : p.configs) for (Variable& v : c.vars) fn(v.expr); // the configurations not active
    for (auto& [k, e] : p.exprs) fn(e);
    for (ViewCamera& c : p.cameras) for (auto& [k, e] : c.exprs) fn(e);
    for (Feature& f : p.features) {
        for (auto& [k, e] : f.exprs) fn(e);
        for (auto& row : f.table) for (TableCell& c : row) fn(c.expr);
        for (std::string& column : f.tableColumns) fn(column); // a variable it sets
    }
    for (Sketch& s : p.sketches) {
        fn(s.offsetExpr);
        for (SkConstraint& c : s.constraints) fn(c.expr);
        for (SkPolygon& g : s.polygons) fn(g.sidesExpr);
        for (SkFormula& f : s.formulas) fn(f.expr);
        for (SkOffset& o : s.offsets) fn(o.expr);
        for (SkText& t : s.texts) { fn(t.heightExpr); fn(t.spacingExpr); fn(t.atExpr); fn(t.angleExpr); }
        for (SkPattern& g : s.patterns) {
            fn(g.countExpr); fn(g.spacingExpr); fn(g.angleExpr); fn(g.staggerExpr); fn(g.marginExpr); fn(g.count2Expr); fn(g.spacing2Expr); fn(g.angle2Expr);
            for (auto& row : g.rows) for (TableCell& c : row) fn(c.expr);
        }
        for (SkEntity& e : s.entities) if (e.type == SkType::Equation) { fn(e.eqX); fn(e.eqY); fn(e.eqZ); fn(e.eqT0); fn(e.eqT1); for (auto& [k, text] : e.eqParams) fn(text); }
    }
}

// The measurements an expression needs, through the variables and other fields it uses too.
void measuresIn(const Part& part, const std::string& text, std::set<std::string>& seen, std::set<std::string>& out) {
    mapTokens(text, [&](const std::string& token) {
        if (!seen.insert(token).second) return token;
        const size_t dot = token.find('.');
        const std::string owner = token.substr(0, dot), field = dot == std::string::npos ? std::string() : token.substr(dot + 1);
        if (field.empty())
            for (const Variable& v : part.variables) if (v.name == token) { measuresIn(part, v.expr, seen, out); return token; }
        if (auto e = part.exprs.find(field); owner == "part" && e != part.exprs.end()) measuresIn(part, e->second, seen, out);
        for (const Feature& f : part.features) {
            if (f.id != owner) continue;
            if (f.kind == Kind::Measure) out.insert(owner);
            else if (auto e = f.exprs.find(field); e != f.exprs.end()) measuresIn(part, e->second, seen, out);
        }
        for (const Sketch& s : part.sketches) {
            if (s.id != owner) continue;
            if (field == "offset") measuresIn(part, s.offsetExpr, seen, out);
            for (const SkConstraint& c : s.constraints) if (field == "d" + std::to_string(c.id)) measuresIn(part, c.expr, seen, out);
        }
        return token;
    });
}
} // namespace

std::vector<FieldInfo> fieldsOf(const Feature& f) {
    std::vector<FieldInfo> out = fieldsOf(f.kind);
    static std::set<std::string> kept; // FieldInfo only points at its texts
    auto add = [&](const std::string& key, const std::string& label, double speed, double min) { out.push_back({kept.insert(key).first->c_str(), kept.insert(label).first->c_str(), speed, min}); };
    if (f.kind == Kind::Fillet)
        for (size_t i = 0; i < f.varPoints.size(); ++i) {
            add("varr_" + std::to_string(i), "Point " + std::to_string(i + 1) + " radius", 0.002, 0.0001);
            add("vart_" + std::to_string(i), "Point " + std::to_string(i + 1) + " position (%)", 0.2, 0);
        }
    if (f.kind == Kind::Point && !f.alongCurve) out.resize(3);
    if (f.kind != Kind::Loft) return out;
    for (int i = 0; i < 2; ++i) for (const auto& [point, length] : f.loftEnds[i].lengths) add(std::string(i ? "end" : "start") + "length_" + std::to_string(point), (i ? "End" : "Start") + std::string(" tangent length at point ") + std::to_string(point), 0.02, 0.001);
    for (int i = 0; i < (int)f.loftGuideEnds.size() && i < (int)f.loftGuides.size(); ++i) {
        if (!f.loftGuideEnds[i].type) continue;
        const std::string n = std::to_string(i + 1);
        add("guide" + n + "length", "Guide " + n + " tangent length", 0.02, 0.001);
        add("guide" + n + "angle", "Guide " + n + " draft angle", 0.1, -89);
    }
    return out;
}
std::vector<FieldInfo> fieldsOf(Kind kind) {
    std::vector<FieldInfo> out;
    switch (kind) {
    case Kind::Fillet: out = {{"radius", "Radius", 0.002, 0.0001}, {"segments", "Segments (0 = auto)", 0.1, 0}, {"radius2", "Radius 2", 0.002, 0.0001}, {"rho", "Rho", 0.002, Feature::kLeastRho, Feature::kMostRho, true},
                              {"conicradius", "Conic radius", 0.002, 0.0001}, {"partialstart", "Start offset (%)", 0.2, 0}, {"partialend", "End offset (%)", 0.2, 0}}; break;
    case Kind::Chamfer: out = {{"distance", "Distance", 0.002, 0.0001}, {"segments", "Segments (0 = auto)", 0.1, 0}, {"distance2", "Distance 2", 0.002, 0.0001}, {"angle", "Angle", 0.2, 0.1},
                               {"distance3", "Distance 3", 0.002, 0.0001}, {"partialstart", "Start offset (%)", 0.2, 0}, {"partialend", "End offset (%)", 0.2, 0}}; break;
    case Kind::Extrude: out = {{"depth", "Depth", 0.01, -1e6}, {"thickness", "Thickness", 0.002, 0.0001}, {"thickness2", "Thickness 2", 0.002, 0.0001}, {"from", "Offset", 0.01, -1e6}, {"endoffset", "End offset", 0.01, -1e6}, {"draftangle", "Draft angle", 0.1, -89},
                               {"depth2", "Depth 2", 0.01, 0.0001}, {"endoffset2", "End offset 2", 0.01, -1e6}, {"draftangle2", "Draft angle 2", 0.1, -89}}; break;
    case Kind::Revolve: out = {{"angle", "Angle", 0.5, 0.01}, {"thickness", "Thickness", 0.002, 0.0001}, {"thickness2", "Thickness 2", 0.002, 0.0001}}; break;
    case Kind::Plane: out = {{"offset", "Offset", 0.01, -1e6}, {"angle", "Angle", 0.5, -360}}; break;
    case Kind::Sweep: out = {{"thickness", "Thickness", 0.002, 0.0001}, {"thickness2", "Thickness 2", 0.002, 0.0001}}; break;
    case Kind::Loft: out = {{"thickness", "Thickness", 0.002, 0.0001}, {"startlength", "Start tangent length", 0.02, 0.001}, {"startangle", "Start draft angle", 0.1, -89}, {"endlength", "End tangent length", 0.02, 0.001}, {"endangle", "End draft angle", 0.1, -89},
                            {"thickness2", "Thickness 2", 0.002, 0.0001}}; break;
    case Kind::Mirror: case Kind::Axis: break;
    case Kind::Point: out = {{"x", "X", 0.01, -1e9}, {"y", "Y", 0.01, -1e9}, {"z", "Z", 0.01, -1e9},
                             {"count", "Count", 0.1, 1}, {"spacing", "Spacing", 0.01, 0}, {"start", "First point at", 0.01, 0}}; break; // the last three along a curve only
    case Kind::LinearPattern: out = {{"count", "Count", 0.1, 1}, {"spacing", "Spacing", 0.01, -1e6}, {"count2", "Count 2", 0.1, 1}, {"spacing2", "Spacing 2", 0.01, -1e6}}; break;
    case Kind::CircularPattern: out = {{"count", "Count", 0.1, 1}, {"angle", "Total angle", 0.5, -360}}; break;
    case Kind::Draft: out = {{"angle", "Draft angle", 0.1, -89}}; break;
    case Kind::Thicken: out = {{"thickness", "Thickness", 0.002, 0.0001}}; break;
    case Kind::Shell: out = {{"thickness", "Thickness", 0.002, 0.0001}}; break;
    case Kind::Component: out = {{"x", "Move X", 0.01, -1e9}, {"y", "Move Y", 0.01, -1e9}, {"z", "Move Z", 0.01, -1e9}, {"rx", "Turn about X", 0.5, -1e9}, {"ry", "Turn about Y", 0.5, -1e9}, {"rz", "Turn about Z", 0.5, -1e9}}; break;
    case Kind::Mate: out = {{"value", "Distance or angle", 0.01, 0}}; break;
    case Kind::CurvePattern: out = {{"count", "Count", 0.1, 1}, {"spacing", "Spacing", 0.01, -1e6}}; break;
    case Kind::FillPattern: out = {{"spacing", "Spacing", 0.01, 1e-6}, {"stagger", "Stagger angle", 0.5, 1}, {"margin", "Margin", 0.01, -1e6}, {"angle", "Direction", 0.5, -1e6}}; break;
    case Kind::MoveCopy: out = {{"x", "Move X", 0.01, -1e9}, {"y", "Move Y", 0.01, -1e9}, {"z", "Move Z", 0.01, -1e9}, {"rx", "Turn about X", 0.5, -1e9}, {"ry", "Turn about Y", 0.5, -1e9}, {"rz", "Turn about Z", 0.5, -1e9},
                                {"scale", "Scale", 0.01, 1e-6, 1e300, true}, {"copies", "Copies", 0.1, 1}}; break;
    case Kind::Knit: out = {{"tolerance", "Knitting tolerance", 0.0001, 1e-9}}; break;
    case Kind::OffsetSurface: out = {{"distance", "Offset distance", 0.01, 0}}; break;
    case Kind::BlendSurface: out = {{"pull1", "Tension 1", 0.01, 0.01, 1e300, true}, {"pull2", "Tension 2", 0.01, 0.01, 1e300, true}}; break;
    }
    return out;
}

bool wholeField(const Feature& f, const std::string& key) {
    return ((key == "count" || key == "count2") && (isCountedPattern(f.kind) || f.kind == Kind::Point)) || (key == "copies" && f.kind == Kind::MoveCopy) ||
           (key == "segments" && (f.kind == Kind::Fillet || f.kind == Kind::Chamfer));
}

double* featureField(Feature& f, const std::string& key) {
    if (key == "x") return &f.x;
    if (key == "y") return &f.y;
    if (key == "z") return &f.z;
    if (key == "tilt") return &f.tiltDeg;
    if (key == "seam") return &f.seamDeg;
    if (key == "segments") return &f.segments;
    switch (f.kind) {
    case Kind::Fillet:
        if (key == "radius") return &f.radius;
        if (key == "radius2") return &f.radius2;
        if (key == "rho") return &f.rho;
        if (key == "conicradius") return &f.conicRadius;
        if (key == "partialstart") return &f.partialStart;
        if (key == "partialend") return &f.partialEnd;
        if (key == "angle") return &f.chamferAngle; // these two wait for it to be a chamfer again
        if (key == "distance3") return &f.radius3;
        if (key.rfind("varr_", 0) == 0 || key.rfind("vart_", 0) == 0) {
            const size_t i = (size_t)std::atoi(key.c_str() + 5);
            if (i < f.varPoints.size()) return key[3] == 'r' ? &f.varPoints[i].r : &f.varPoints[i].t;
        }
        break;
    case Kind::Chamfer:
        if (key == "partialstart") return &f.partialStart;
        if (key == "partialend") return &f.partialEnd;
        if (key == "rho") return &f.rho; // these two wait for it to be a fillet again
        if (key == "conicradius") return &f.conicRadius;
        if (key == "distance") return &f.radius;
        if (key == "distance2") return &f.radius2;
        if (key == "distance3") return &f.radius3;
        if (key == "angle") return &f.chamferAngle;
        break;
    case Kind::Extrude:
        if (key == "depth") return &f.c;
        if (key == "thickness") return &f.thickness;
        if (key == "from") return &f.fromDistance;
        if (key == "endoffset") return &f.endOffset;
        if (key == "draftangle") return &f.draftAngle;
        if (key == "thickness2") return &f.thickness2;
        if (key == "depth2") return &f.c2;
        if (key == "endoffset2") return &f.endOffset2;
        if (key == "draftangle2") return &f.draftAngle2;
        break;
    case Kind::Sweep: case Kind::Loft: {
        if (key == "thickness") return &f.thickness;
        if (key == "thickness2") return &f.thickness2;
        for (int i = 0; i < 2 + (int)f.loftGuides.size() && f.kind == Kind::Loft; ++i) {
            const std::string end = i == 0 ? "start" : i == 1 ? "end" : "guide" + std::to_string(i - 1);
            if (key == end + "length") return &f.loftEnd(i).length;
            if (key == end + "angle") return &f.loftEnd(i).angle;
            if (i < 2) for (auto& [point, length] : f.loftEnds[i].lengths) if (key == end + "length_" + std::to_string(point)) return &length;
        }
        break;
    }
    case Kind::Plane:
        if (key == "offset") return &f.c;
        if (key == "angle") return &f.tiltDeg; // through a line at an angle to a plane
        break;
    case Kind::Point:
        if (key == "count") return &f.a;
        if (key == "spacing") return &f.b;
        if (key == "start") return &f.fromDistance;
        break;
    case Kind::LinearPattern:
        if (key == "count") return &f.a;
        if (key == "spacing") return &f.b;
        if (key == "count2") return &f.count2;
        if (key == "spacing2") return &f.spacing2;
        break;
    case Kind::CircularPattern:
        if (key == "count") return &f.a;
        if (key == "angle") return &f.b;
        break;
    case Kind::Revolve:
        if (key == "thickness") return &f.thickness;
        if (key == "thickness2") return &f.thickness2;
        [[fallthrough]];
    case Kind::Draft:
        if (key == "angle") return &f.a;
        break;
    case Kind::Thicken: case Kind::Shell:
        if (key == "thickness") return &f.thickness;
        break;
    case Kind::Component:
        if (key == "x") return &f.x;
        if (key == "y") return &f.y;
        if (key == "z") return &f.z;
        if (key == "rx") return &f.a;
        if (key == "ry") return &f.b;
        if (key == "rz") return &f.c;
        break;
    case Kind::Mate:
        if (key == "value") return &f.c;
        break;
    case Kind::CurvePattern:
        if (key == "count") return &f.a;
        if (key == "spacing") return &f.b;
        break;
    case Kind::FillPattern:
        if (key == "spacing") return &f.b;
        if (key == "stagger") return &f.fillStagger;
        if (key == "margin") return &f.fillMargin;
        if (key == "angle") return &f.tiltDeg;
        break;
    case Kind::MoveCopy:
        if (key == "rx") return &f.a;
        if (key == "ry") return &f.b;
        if (key == "rz") return &f.c;
        if (key == "scale") return &f.moveScale;
        if (key == "copies") return &f.moveCount;
        break;
    case Kind::Knit:
        if (key == "tolerance") return &f.tolerance;
        break;
    case Kind::OffsetSurface:
        if (key == "distance") return &f.c;
        break;
    case Kind::BlendSurface:
        if (key == "pull1") return &f.pull1;
        if (key == "pull2") return &f.pull2;
        break;
    default: break;
    }
    return nullptr;
}

namespace {
const char* kindLabel(Kind k) {
    switch (k) {
    case Kind::Fillet: return "Fillet";
    case Kind::Chamfer: return "Chamfer";
    case Kind::Extrude: return "Extrude";
    case Kind::Plane: return "Plane";
    case Kind::Sweep: return "Sweep";
    case Kind::Loft: return "Loft";
    case Kind::Mirror: return "Mirror";
    case Kind::LinearPattern: return "LinearPattern";
    case Kind::CircularPattern: return "CircularPattern";
    case Kind::Axis: return "Axis";
    case Kind::Point: return "Point";
    case Kind::Draft: return "Draft";
    case Kind::Thicken: return "Thicken";
    case Kind::Knit: return "Knit";
    case Kind::OffsetSurface: return "OffsetSurface";
    case Kind::Boolean: return "Boolean";
    case Kind::DeleteBody: return "DeleteBody";
    case Kind::DeleteFace: return "DeleteFace";
    case Kind::SplitLine: return "SplitLine";
    case Kind::Shell: return "Shell";
    case Kind::Component: return "Component";
    case Kind::Mate: return "Mate";
    case Kind::CurvePattern: return "CurvePattern";
    case Kind::SketchPattern: return "PointPattern";
    case Kind::FillPattern: return "FillPattern";
    case Kind::VariablePattern: return "VariablePattern";
    case Kind::TablePattern: return "TablePattern";
    case Kind::InsertPart: return "InsertPart";
    case Kind::MoveCopy: return "MoveCopy";
    case Kind::ProjectCurve: return "ProjectCurve";
    case Kind::PlanarSurface: return "PlanarSurface";
    case Kind::FillSurface: return "FillSurface";
    case Kind::BlendSurface: return "BlendSurface";
    case Kind::Measure: return "Measure";
    default: return "Revolve";
    }
}
// Surface versions are named apart, as SolidWorks' Surface-Extrude1: "SurfaceExtrude1", numbered among themselves.
std::string kindLabelOf(const Feature& f) {
    const std::string base = kindLabel(f.kind);
    return f.surface ? "Surface" + base : base;
}
bool nameTaken(const Part& part, const std::string& name) {
    for (const Sketch& s : part.sketches) if (s.name == name) return true;
    for (const Feature& f : part.features) if (f.name == name) return true;
    return false;
}
// The position-based name, moved up past any number someone gave to something else by hand.
std::string automaticName(const Part& part, const char* label, int position) {
    std::string name;
    do name = label + std::to_string(position++); while (nameTaken(part, name));
    return name;
}
bool isDimensionType(ConType t) { return t == ConType::PointLineDistance || t == ConType::Distance || t == ConType::HDistance || t == ConType::VDistance || t == ConType::Radius || t == ConType::Angle; }
bool wordChar(char c) { return std::isalnum((unsigned char)c) || c == '_'; }

// Calls fn on each run of name characters, and copies everything else through.
template <class Fn> std::string mapTokens(const std::string& text, bool (*inToken)(char), Fn fn) {
    std::string out;
    for (size_t i = 0; i < text.size();) {
        if (!inToken(text[i])) { out += text[i++]; continue; }
        size_t end = i;
        while (end < text.size() && inToken(text[end])) ++end;
        out += fn(text.substr(i, end - i));
        i = end;
    }
    return out;
}
} // namespace

std::string sketchName(const Part& part, const Sketch& s) {
    if (!s.name.empty()) return s.name;
    int position = 1;
    for (const Sketch& k : part.sketches) { if (&k == &s || k.id == s.id) break; ++position; }
    return automaticName(part, "Sketch", position);
}

std::string featureName(const Part& part, const Feature& f) {
    if (!f.name.empty()) return f.name;
    int position = 1;
    if (f.kind == Kind::Component && !f.file.empty()) { // its part's name, numbered among the copies of that part, as SolidWorks' bracket<1>
        const size_t slash = f.file.find_last_of("/\\"), dot = f.file.rfind('.');
        const std::string stem = f.file.substr(slash == std::string::npos ? 0 : slash + 1, dot != std::string::npos && (slash == std::string::npos || dot > slash) ? dot - (slash == std::string::npos ? 0 : slash + 1) : std::string::npos);
        for (const Feature& k : part.features) { if (k.id == f.id) break; if (k.kind == Kind::Component && k.file == f.file) ++position; }
        return stem + "<" + std::to_string(position) + ">";
    }
    for (const Feature& k : part.features) { if (k.id == f.id) break; if (k.kind == f.kind && k.surface == f.surface) ++position; }
    return automaticName(part, kindLabelOf(f).c_str(), position);
}

std::string folderName(const Part& part, const TreeFolder& f) {
    if (!f.name.empty()) return f.name;
    int position = 1;
    for (const TreeFolder& k : part.folders) { if (k.id == f.id) break; ++position; }
    return "Folder" + std::to_string(position);
}

std::vector<std::string> folderChain(const Part& part, const std::string& folder) {
    std::vector<std::string> chain;
    for (std::string at = folder; !at.empty() && chain.size() <= part.folders.size();) {
        const TreeFolder* t = nullptr;
        for (const TreeFolder& k : part.folders) if (k.id == at) t = &k;
        if (!t || std::find(chain.begin(), chain.end(), at) != chain.end()) break;
        chain.insert(chain.begin(), at);
        at = t->parent;
    }
    return chain;
}

int folderFeatureCount(const Part& part, const std::string& folder) {
    int n = 0;
    for (const Feature& f : part.features) {
        const std::vector<std::string> chain = folderChain(part, f.folder);
        n += std::find(chain.begin(), chain.end(), folder) != chain.end();
    }
    return n;
}

std::string annotKey(const std::string& host, const std::string& field) { return host + "." + field; }
std::string annotKey(const std::string& sketch, int id) { return annotKey(sketch, "d" + std::to_string(id)); }

SkConstraint* annotationByKey(Part& part, const std::string& key) {
    const size_t dot = key.find('.');
    if (dot == std::string::npos) return nullptr;
    const std::string host = key.substr(0, dot), field = key.substr(dot + 1);
    for (Sketch& s : part.sketches)
        if (s.id == host) {
            for (SkConstraint& c : s.constraints) if ("d" + std::to_string(c.id) == field) return &c;
            return nullptr;
        }
    for (Feature& f : part.features)
        if (f.id == host) { const auto at = f.annotations.find(field); return at == f.annotations.end() ? nullptr : &at->second; }
    return nullptr;
}

void eachAnnotation(Part& part, const std::function<void(const std::string& key, SkConstraint& c)>& take) {
    for (Sketch& s : part.sketches) for (SkConstraint& c : s.constraints) if (c.annotation != kAnnotNone) take(annotKey(s.id, c.id), c);
    for (Feature& f : part.features) for (auto& [field, c] : f.annotations) if (c.annotation != kAnnotNone) take(annotKey(f.id, field), c);
}

void tidyFolders(Part& part) {
    std::vector<Feature>& fs = part.features;
    auto find = [&](const std::string& id) -> TreeFolder* { for (TreeFolder& t : part.folders) if (t.id == id) return &t; return nullptr; };
    // Parents that are missing, or that would make a loop, go.
    for (TreeFolder& t : part.folders) {
        if (!t.parent.empty() && !find(t.parent)) t.parent.clear();
        std::set<std::string> seen = {t.id};
        for (const TreeFolder* p = find(t.parent); p; p = find(p->parent))
            if (!seen.insert(p->id).second) { t.parent.clear(); break; }
    }
    for (Feature& f : fs) if (!f.folder.empty() && !find(f.folder)) f.folder.clear();
    std::vector<std::vector<std::string>> chains;
    for (const Feature& f : fs) chains.push_back(folderChain(part, f.folder));
    // A feature between two of a folder, and outside it, joins it (the innermost folder both are in).
    for (size_t i = 1; i + 1 < fs.size(); ++i) {
        const auto &a = chains[i - 1], &b = chains[i + 1], &c = chains[i];
        size_t common = 0;
        while (common < a.size() && common < b.size() && a[common] == b[common]) ++common;
        if (c.size() >= common || !std::equal(c.begin(), c.end(), a.begin())) continue;
        fs[i].folder = a[common - 1];
        chains[i].assign(a.begin(), a.begin() + common);
    }
    // Only a folder's first run keeps it: a later feature naming a folder already left steps out to the folder it's
    // still allowed in.
    std::vector<std::string> open;
    std::set<std::string> closed;
    for (size_t i = 0; i < fs.size(); ++i) {
        std::vector<std::string>& c = chains[i];
        size_t keep = 0;
        while (keep < open.size() && keep < c.size() && open[keep] == c[keep]) ++keep;
        for (size_t k = keep; k < open.size(); ++k) closed.insert(open[k]);
        size_t cut = keep;
        while (cut < c.size() && !closed.count(c[cut])) ++cut;
        if (cut < c.size()) { c.resize(cut); fs[i].folder = c.empty() ? std::string() : c.back(); }
        open = c;
    }
    // Folders without a feature or an annotation, their subfolders' included, go.
    std::set<std::string> used;
    for (const auto& c : chains) used.insert(c.begin(), c.end());
    // Annotations have folders of their own in the same list: a folder with features takes no annotation and no annotation folder.
    for (TreeFolder& t : part.folders) if (!used.count(t.id) && used.count(t.parent)) t.parent.clear();
    std::set<std::string> labelled;
    eachAnnotation(part, [&](const std::string&, SkConstraint& c) {
        if (c.folder.empty()) return;
        if (!find(c.folder) || used.count(c.folder)) { c.folder.clear(); return; }
        for (const std::string& id : folderChain(part, c.folder)) labelled.insert(id);
    });
    used.insert(labelled.begin(), labelled.end());
    part.folders.erase(std::remove_if(part.folders.begin(), part.folders.end(), [&](const TreeFolder& t) { return !used.count(t.id); }), part.folders.end());
    // A folder that went takes its color with it.
    auto gone = [&](const auto& entry) { return entry.first.rfind(folderColorKey(""), 0) == 0 && !find(entry.first.substr(folderColorKey("").size())); };
    std::erase_if(part.colors, gone);
    std::erase_if(part.colorLinks, gone);
}

void eachPointRef(Feature& f, const std::function<void(PlaneRef&)>& take) {
    for (std::vector<PlaneRef>* list : {&f.planeRefs, &f.startRefs, &f.planeRefs2, &f.dirRefs, &f.refs2, &f.loftEnds[0].dir, &f.loftEnds[1].dir})
        for (PlaneRef& r : *list) if (r.type == PlaneRef::Point) take(r);
}

namespace {
std::vector<int> sketchUsers(const Part& part, const Sketch& s) { // the features built from it, as orderSketchesByTree
    std::vector<int> users;
    for (size_t i = 0; i < part.features.size(); ++i) {
        const Feature& f = part.features[i];
        if (f.sketch == s.id || f.path == s.id || f.loftCenter == s.id || std::find(f.sections.begin(), f.sections.end(), s.id) != f.sections.end() ||
            std::find(f.loftGuides.begin(), f.loftGuides.end(), s.id) != f.loftGuides.end()) users.push_back((int)i);
    }
    return users;
}
bool sketchThere(const Part& part, const Sketch& s, int step) {
    const std::vector<int> users = sketchUsers(part, s);
    if (!users.empty()) {
        if (users[0] > step) return false;
        for (int i : users) if (!part.features[i].suppressed) return true;
        return false;
    }
    if (sketchSlot(part, s) >= step) return false;
    std::string word; // on a suppressed feature's face or plane: it goes with it
    for (size_t k = 0; k <= s.face.size(); ++k) {
        const char ch = k < s.face.size() ? s.face[k] : ' ';
        if (std::isalnum((unsigned char)ch) || ch == '_') { word += ch; continue; }
        for (const Feature& f : part.features) if (f.suppressed && f.id == word) return false;
        word.clear();
    }
    return true;
}
std::string givenPointName(const Sketch& s, int id) {
    const auto it = s.pointNames.find(id);
    return it == s.pointNames.end() || !findPoint(s, id) ? std::string() : it->second;
}
// By-name references after the point keyed idKey went from `was` to `now`: they follow it, or go back to its id when the
// name is taken off. When another point still has the old name, they stay on that one.
void pointRenamed(Part& part, const std::string& was, const std::string& now, const std::string& idKey) {
    if (was.empty() || was == now) return;
    for (const Feature& f : part.features) if (f.kind == Kind::Point && f.name == was) return;
    for (const Sketch& s : part.sketches) for (const auto& [id, name] : s.pointNames) if (name == was && findPoint(s, id)) return;
    const std::string from = kNamedPointPrefix + was, to = now.empty() ? idKey : kNamedPointPrefix + now;
    for (Feature& f : part.features) eachPointRef(f, [&](PlaneRef& r) { if (r.key == from) r.key = to; });
    for (Sketch& s : part.sketches) for (SkRef& r : s.refs) if (r.key == from) r.key = to;
}
} // namespace

int sketchStep(const Part& part, const Sketch& s) {
    const std::vector<int> users = sketchUsers(part, s);
    return users.empty() ? sketchSlot(part, s) + 1 : users[0];
}

std::vector<NamedPoint> namedPoints(const Part& part, const std::vector<RefPoint>* points, int step, double scale) {
    std::vector<NamedPoint> out;
    for (int i = 0; i < step && i < (int)part.features.size(); ++i) {
        const Feature& f = part.features[i];
        if (f.kind != Kind::Point || f.name.empty() || f.suppressed) continue;
        NamedPoint n{f.name, f.id};
        if (points) {
            const auto at = std::find_if(points->begin(), points->end(), [&](const RefPoint& p) { return p.id == f.id; });
            if (at == points->end()) continue; // it couldn't be worked out
            for (int k = 0; k < 3; ++k) n.at[k] = at->at[k];
        }
        out.push_back(n);
    }
    for (const Sketch& s : part.sketches) {
        if (s.pointNames.empty() || !sketchThere(part, s, step)) continue;
        for (const auto& [id, name] : s.pointNames) {
            const SkPoint* p = findPoint(s, id);
            if (!p) continue;
            NamedPoint n{name, s.id, id};
            sketchToWorld(s, p->x, p->y, scale, n.at, p->z);
            for (double& v : n.at) v /= scale;
            out.push_back(n);
        }
    }
    return out;
}

std::string pointNameOf(const Part& part, const std::string& key) {
    auto after = [&](const char* prefix) { return key.substr(std::char_traits<char>::length(prefix)); };
    if (key.rfind(kNamedPointPrefix, 0) == 0) return after(kNamedPointPrefix);
    if (key.rfind(kRefPointPrefix, 0) == 0) { 
        const std::string id = after(kRefPointPrefix);
        if (const Feature* f = findFeature(part, id)) return f->name;
        const Feature* f = findFeature(part, id.substr(0, id.find('/'))); // point2/3: its third
        return !f || f->name.empty() ? std::string() : f->name + " " + id.substr(id.find('/') + 1);
    }
    if (key.rfind(kSketchPointPrefix, 0) != 0) return {};
    const std::string rest = after(kSketchPointPrefix);
    const size_t bar = rest.find('|');
    const Sketch* s = bar == std::string::npos ? nullptr : findSketch(part, rest.substr(0, bar));
    return s ? givenPointName(*s, std::atoi(rest.c_str() + bar + 1)) : std::string();
}

std::string pointIdKey(const Part& part, const std::string& name, int step, const std::string& skip) {
    std::string key;
    for (const NamedPoint& n : namedPoints(part, nullptr, step, 1)) {
        if (n.name != name || n.owner == skip) continue;
        if (!key.empty()) return {};
        key = n.item ? kSketchPointPrefix + n.owner + "|" + std::to_string(n.item) : kRefPointPrefix + n.owner;
    }
    return key;
}

bool renameSketchPoint(Part& part, Sketch& s, int point, const std::string& wanted, std::string* why) {
    auto refuse = [&](const std::string& text) { if (why) *why = text; return false; };
    std::string name = wanted;
    const size_t first = name.find_first_not_of(' '), last = name.find_last_not_of(' ');
    name = first == std::string::npos ? "" : name.substr(first, last - first + 1);
    for (char c : name) if (!wordChar(c) && c != ' ') return refuse("Names can only use letters, digits, spaces and underscores.");
    if (name.size() > 5 && name.compare(0, 5, "Point") == 0 && name.find_first_not_of("0123456789", 5) == std::string::npos) return refuse("Point and a number is kept for the automatic names.");
    if (!name.empty()) for (const auto& [id, other] : s.pointNames) if (id != point && other == name && findPoint(s, id)) return refuse("Another point of this sketch is already named " + name + ".");
    const std::string was = givenPointName(s, point);
    if (name.empty()) s.pointNames.erase(point); else s.pointNames[point] = name;
    pointRenamed(part, was, name, kSketchPointPrefix + s.id + "|" + std::to_string(point));
    return true;
}

std::set<std::string> featureUses(const Part& part, const Feature& f) {
    std::set<std::string> features, sketches;
    for (const Feature& k : part.features) if (k.id != f.id) features.insert(k.id);
    for (const Sketch& s : part.sketches) sketches.insert(s.id);
    std::set<std::string> uses, read;
    // What a by-name reference uses: the points of that name there before f, or, when there's none, any that would be there
    // later, so moving f before its point is still refused.
    int step = (int)part.features.size();
    for (int i = 0; i < (int)part.features.size(); ++i) if (part.features[i].id == f.id) step = i;
    auto takeNamed = [&](const std::string& name, std::vector<std::string>& more) {
        bool any = false;
        for (int at : {step, (int)part.features.size()}) {
            for (const NamedPoint& n : namedPoints(part, nullptr, at, 1)) {
                if (n.name != name || n.owner == f.id) continue;
                any = true;
                if (!n.item) uses.insert(n.owner); else if (!read.count(n.owner)) more.push_back(n.owner);
            }
            if (any) break;
        }
    };
    // Each word of the text that names another feature. Names are skipped, and expressions but for the measurements they
    // need: nothing else in them waits for the build.
    std::set<std::string> seen;
    auto scan = [&](const Part& mini, std::vector<std::string>& more) {
        Part expressions = mini;
        forEachExpression(expressions, [&](const std::string& e) { measuresIn(part, e, seen, uses); });
        std::istringstream in(serializeProject(mini));
        for (std::string line; std::getline(in, line);) {
            const std::string kind = line.substr(0, line.find('\t'));
            if (kind == "expr" || kind == "skconstraint" || kind == "fname" || kind == "skname" || kind == "skpointname" || kind == "variable" || kind == "partexpr") continue;
            for (size_t at; (at = line.find(std::string("\t") + kNamedPointPrefix)) != std::string::npos;) {
                const size_t from = at + 1 + std::char_traits<char>::length(kNamedPointPrefix), end = std::min(line.find('\t', from), line.size());
                takeNamed(line.substr(from, end - from), more);
                line.erase(at, end - at);
            }
            std::string word;
            for (size_t k = 0; k <= line.size(); ++k) {
                const char ch = k < line.size() ? line[k] : ' ';
                if (std::isalnum((unsigned char)ch) || ch == '_') { word += ch; continue; }
                if (features.count(word)) uses.insert(word);
                if (sketches.count(word) && !read.count(word)) more.push_back(word);
                word.clear();
            }
        }
    };
    Part mini;
    mini.features.push_back(f);
    std::vector<std::string> more;
    scan(mini, more);
    while (!more.empty()) { // the sketches it names, and those they name
        const std::string id = more.back();
        more.pop_back();
        if (!read.insert(id).second) continue;
        Part one;
        for (const Sketch& s : part.sketches) if (s.id == id) one.sketches.push_back(s);
        scan(one, more);
    }
    return uses;
}

std::string orderProblem(const Part& part) {
    std::map<std::string, size_t> at;
    for (size_t i = 0; i < part.features.size(); ++i) at[part.features[i].id] = i;
    for (size_t i = 0; i < part.features.size(); ++i)
        for (const std::string& used : featureUses(part, part.features[i]))
            if (at[used] > i) {
                const Feature* u = nullptr;
                for (const Feature& k : part.features) if (k.id == used) u = &k;
                return featureName(part, part.features[i]) + " uses " + (u ? featureName(part, *u) : used) + ", which would come after it";
            }
    return {};
}

bool moveTreeItems(Part& part, const std::vector<std::string>& features, const std::vector<std::string>& folders, int before,
                   const std::string& folder, std::string* why, const std::vector<std::string>& annotations) {
    const std::vector<std::string> into = folderChain(part, folder);
    for (const std::string& d : folders)
        if (std::find(into.begin(), into.end(), d) != into.end()) { if (why) *why = "a folder can't go inside itself"; return false; }
    auto inMoved = [&](const std::string& featureFolder) { // inside one of the folders that move
        for (const std::string& c : folderChain(part, featureFolder)) if (std::find(folders.begin(), folders.end(), c) != folders.end()) return true;
        return false;
    };
    std::vector<Feature>& fs = part.features;
    std::vector<Feature> moved, rest;
    int insert = 0;
    for (int i = 0; i < (int)fs.size(); ++i) {
        const bool goes = std::find(features.begin(), features.end(), fs[i].id) != features.end() || inMoved(fs[i].folder);
        if (goes) moved.push_back(fs[i]);
        else { rest.push_back(fs[i]); if (i < before) ++insert; }
    }
    std::vector<std::string> labels; // the annotations that go by themselves
    bool carried = false;            // some go with their folder
    eachAnnotation(part, [&](const std::string& key, SkConstraint& c) {
        if (inMoved(c.folder)) carried = true;
        else if (std::find(annotations.begin(), annotations.end(), key) != annotations.end()) labels.push_back(key);
    });
    if (moved.empty() && labels.empty() && !carried) return false;
    // Features and annotations have folders of their own: one that holds the other kind takes nothing of this one.
    bool holdsFeatures = false, holdsAnnotations = false;
    if (!into.empty()) {
        auto holds = [&](const std::string& d) { const std::vector<std::string> c = folderChain(part, d); return !c.empty() && c.front() == into.front(); };
        for (const Feature& f : fs) holdsFeatures |= holds(f.folder);
        eachAnnotation(part, [&](const std::string&, SkConstraint& c) { holdsAnnotations |= holds(c.folder); });
    }
    if ((holdsFeatures && (!labels.empty() || carried)) || (holdsAnnotations && !moved.empty()) || (!into.empty() && !moved.empty() && (!labels.empty() || carried))) {
        if (why) *why = "features and annotations have folders of their own";
        return false;
    }
    for (Feature& f : moved) if (!inMoved(f.folder)) f.folder = folder;
    rest.insert(rest.begin() + insert, moved.begin(), moved.end());
    std::vector<Feature> old = std::move(fs);
    fs = std::move(rest);
    const std::string problem = moved.empty() ? std::string() : orderProblem(part); // annotations have no order to break
    if (!problem.empty()) {
        // Only refused when the move makes it: a part already out of order can still be tidied.
        std::vector<Feature> now = std::move(fs);
        fs = old;
        const bool already = !orderProblem(part).empty();
        if (!already) { if (why) *why = problem; return false; }
        fs = std::move(now);
    }
    for (const std::string& key : labels) annotationByKey(part, key)->folder = folder;
    for (TreeFolder& t : part.folders) {
        if (std::find(folders.begin(), folders.end(), t.id) == folders.end()) continue;
        bool nested = false; // inside another folder that moves: it stays there
        for (const std::string& c : folderChain(part, t.parent)) nested |= std::find(folders.begin(), folders.end(), c) != folders.end();
        if (!nested) t.parent = folder;
    }
    tidyFolders(part);
    return true;
}

std::string addTreeFolder(Part& part, const std::string& parent) {
    std::string id;
    auto taken = [&] { for (const TreeFolder& t : part.folders) if (t.id == id) return true; return false; };
    do id = "folder" + std::to_string(++part.idCounters["folder"]); while (taken());
    part.folders.push_back({id, "", parent});
    return id;
}

int sketchSlot(const Part& part, const Sketch& s) {
    if (s.after == kSketchAtTop) return -1;
    for (size_t i = 0; i < part.features.size(); ++i) if (part.features[i].id == s.after) return (int)i;
    return sketchNeeds(part, s); // not known, or its feature is gone
}

// The sketch list in the tree's order, so "the sketches before this one" (what an open sketch shows and can snap to, and
// the automatic names) follow where they were moved to in the tree, not when they were made. A sketch stands at the first
// feature built from it, or where it was placed when nothing uses it (sketchSlot). One that uses another's points or
// curves still comes after it, so no reference is lost by a move. Ids never change; only automatic names follow.
void orderSketchesByTree(Part& part) {
    if (part.sketches.size() < 2) return;
    std::map<std::string, double> rank;
    for (size_t i = 0; i < part.features.size(); ++i) {
        const Feature& f = part.features[i];
        std::vector<std::string> ids = {f.sketch, f.path, f.loftCenter};
        ids.insert(ids.end(), f.sections.begin(), f.sections.end());
        ids.insert(ids.end(), f.loftGuides.begin(), f.loftGuides.end());
        for (const std::string& id : ids) if (!id.empty() && !rank.count(id)) rank[id] = (double)i - 0.5; // just before its feature
    }
    std::vector<std::pair<double, size_t>> order;
    for (size_t k = 0; k < part.sketches.size(); ++k) {
        const Sketch& s = part.sketches[k];
        const auto it = rank.find(s.id);
        order.push_back({it != rank.end() ? it->second : sketchSlot(part, s) + 0.25, k}); // after its feature
    }
    std::stable_sort(order.begin(), order.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    std::vector<Sketch> sorted;
    for (const auto& o : order) sorted.push_back(std::move(part.sketches[o.second]));
    // A sketch that refers to a later one moves down to just after it.
    auto uses = [](const Sketch& s, const Sketch& other) {
        for (const SkRef& r : s.refs) if (r.key.find("|" + other.id + "|") != std::string::npos) return true;
        for (const SkRef& r : s.refs) if (r.key.rfind(kNamedPointPrefix, 0) == 0) for (const auto& [id, name] : other.pointNames) if (r.key == kNamedPointPrefix + name) return true;
        return false;
    };
    for (size_t pass = 0; pass < sorted.size(); ++pass) {
        bool moved = false;
        for (size_t a = 0; a < sorted.size() && !moved; ++a)
            for (size_t b = sorted.size(); b-- > a + 1 && !moved;)
                if (uses(sorted[a], sorted[b]) && !uses(sorted[b], sorted[a])) {
                    Sketch s = std::move(sorted[a]);
                    sorted.erase(sorted.begin() + a);
                    sorted.insert(sorted.begin() + b, std::move(s));
                    moved = true;
                }
        if (!moved) break;
    }
    part.sketches = std::move(sorted);
}

int sketchNeeds(const Part& part, const Sketch& s) {
    std::set<std::string> ids;
    for (const Feature& f : part.features) ids.insert(f.id);
    std::string text = s.face;
    for (const SkRef& r : s.refs) {
        if (r.key.rfind(kNamedPointPrefix, 0) != 0) { text += " " + r.key; continue; }
        for (const Feature& f : part.features) if (f.kind == Kind::Point && r.key == kNamedPointPrefix + f.name) text += " " + f.id;
    }
    std::set<std::string> named;
    std::string word;
    for (size_t k = 0; k <= text.size(); ++k) {
        const char ch = k < text.size() ? text[k] : ' ';
        if (std::isalnum((unsigned char)ch) || ch == '_') { word += ch; continue; }
        if (ids.count(word)) named.insert(word);
        word.clear();
    }
    int slot = -1;
    for (size_t i = 0; i < part.features.size(); ++i) if (named.count(part.features[i].id)) slot = (int)i;
    return slot;
}
std::string sketchItemName(const Sketch& s, int id) {
    if (skIsRef(s, id)) return findPoint(s, id) ? "Reference point" : "Reference curve";
    int position = 0;
    if (findPoint(s, id)) {
        if (const std::string own = givenPointName(s, id); !own.empty()) return own;
        for (const SkPoint& p : s.points) { if (!skIsRef(s, p.id)) ++position; if (p.id == id) return "Point" + std::to_string(position); }
    }
    if (const SkEntity* e = findEntity(s, id)) {
        for (const SkEntity& k : s.entities) {
            if (k.type == e->type && !skIsRef(s, k.id)) ++position;
            if (k.id == id) return (e->type == SkType::Line ? "Line" : e->type == SkType::Circle ? "Circle" : "Arc") + std::to_string(position);
        }
    }
    for (const SkConstraint& c : s.constraints) {
        if (isDimensionType(c.type) && !skIsRef(s, c.a)) ++position;
        if (c.id == id) return c.name.empty() ? "D" + std::to_string(position) : c.name; // its own name, when given one
    }
    return "item";
}

std::string equationName(std::string name) { std::replace(name.begin(), name.end(), ' ', '_'); return name; }

// Names with spaces, typed as they're shown in "3D Path.D1" or "D1@3D Path", as one word each. The longest first, so
// "3D Path" isn't taken for a "Path" after something else.
std::string joinNames(const Part& part, std::string text) {
    std::vector<std::string> names;
    for (const Sketch& s : part.sketches) if (s.name.find(' ') != std::string::npos) names.push_back(s.name);
    for (const Feature& f : part.features) if (f.name.find(' ') != std::string::npos) names.push_back(f.name);
    std::sort(names.begin(), names.end(), [](const std::string& a, const std::string& b) { return a.size() > b.size(); });
    for (const std::string& name : names)
        for (size_t at = 0; (at = text.find(name, at)) != std::string::npos; at += name.size()) {
            const char before = at ? text[at - 1] : ' ', after = at + name.size() < text.size() ? text[at + name.size()] : ' ';
            if (before == '@' ? !wordChar(after) : after == '.' && !wordChar(before) && before != '.') text.replace(at, name.size(), equationName(name));
        }
    return text;
}

std::string exprToDisplay(const Part& part, const std::string& text) {
    return mapTokens(text, [](char c) { return wordChar(c) || c == '.'; }, [&](const std::string& token) -> std::string {
        size_t dot = token.find('.');
        if (dot == std::string::npos) { // a measurement goes by its name alone
            if (!variableNamed(part, token)) for (const Feature& f : part.features) if (f.kind == Kind::Measure && f.id == token) return equationName(featureName(part, f));
            return token;
        }
        const std::string owner = token.substr(0, dot), field = token.substr(dot + 1);
        for (const Feature& f : part.features) {
            if (f.id != owner) continue;
            const std::string name = featureName(part, f);
            for (const Feature& k : part.features) if (k.id != f.id && k.name == name) return token; // points may share a name: the id tells them apart when typed back
            return name + "." + field;
        }
        for (const Sketch& s : part.sketches) {
            if (s.id != owner) continue;
            // A dimension's id climbs, so what's shown is its place in the sketch.
            if (field.size() > 1 && field[0] == 'd') return sketchName(part, s) + "." + sketchItemName(s, std::atoi(field.c_str() + 1));
            return sketchName(part, s) + "." + field;
        }
        return token;
    });
}

std::string exprToStored(const Part& part, const std::string& text) {
    return mapTokens(joinNames(part, text), [](char c) { return wordChar(c) || c == '.' || c == '@'; }, [&](const std::string& token) -> std::string {
        std::string owner, field;
        size_t at = token.find('@'), dot = token.find('.');
        if (at != std::string::npos) { field = token.substr(0, at); owner = token.substr(at + 1); }
        else if (dot != std::string::npos) { owner = token.substr(0, dot); field = token.substr(dot + 1); }
        else {
            if (!variableNamed(part, token)) for (const Feature& f : part.features) if (f.kind == Kind::Measure && equationName(featureName(part, f)) == token) return f.id;
            return token;
        }
        for (const Sketch& s : part.sketches) {
            if (equationName(sketchName(part, s)) != owner) continue;
            for (const SkConstraint& c : s.constraints) // D2, or a name the user gave it
                if (isDimensionType(c.type) && sketchItemName(s, c.id) == field) return s.id + ".d" + std::to_string(c.id);
            return s.id + "." + field;
        }
        for (const Feature& f : part.features) if (equationName(featureName(part, f)) == owner) return f.id + "." + field;
        return token; // a number, a variable, or an id typed directly
    });
}

std::string idsToNames(const Part& part, const std::string& text) {
    std::string out;
    for (size_t i = 0; i < text.size();) {
        if (!wordChar(text[i])) { out += text[i++]; continue; }
        size_t end = i;
        while (end < text.size() && wordChar(text[end])) ++end;
        const std::string word = text.substr(i, end - i);
        i = end;
        const Feature* feature = nullptr;
        const Sketch* sketch = nullptr;
        for (const Feature& f : part.features) if (f.id == word) feature = &f;
        for (const Sketch& s : part.sketches) if (s.id == word) sketch = &s;
        if (sketch) { out += sketchName(part, *sketch); continue; }
        if (!feature) { out += word; continue; }
        out += featureName(part, *feature);
        // Faces made from a sketch curve are named after its id: extrude1/side/e12.
        static const std::string side = "/side/e";
        const Sketch* source = findSketch(part, feature->sketch);
        if (source && text.compare(i, side.size(), side) == 0) {
            size_t digits = i + side.size(), stop = digits;
            while (stop < text.size() && std::isdigit((unsigned char)text[stop])) ++stop;
            if (stop > digits) {
                out += "/side/" + sketchItemName(*source, std::atoi(text.substr(digits, stop - digits).c_str()));
                i = stop;
            }
        }
    }
    return out;
}

bool renameItem(Part& part, std::string& nameField, const std::string& wanted, std::string* why) {
    std::string name = wanted;
    size_t first = name.find_first_not_of(' '), last = name.find_last_not_of(' ');
    name = first == std::string::npos ? "" : name.substr(first, last - first + 1);
    for (char c : name)
        if (!wordChar(c) && c != ' ') { if (why) *why = "Names can only use letters, digits, spaces and underscores."; return false; }
    const Feature* point = nullptr; // the point feature being renamed, if it is one
    for (const Feature& f : part.features) if (&f.name == &nameField && f.kind == Kind::Point) point = &f;
    if (name != nameField && !name.empty()) {
        // Point features may share a name of their own: each configuration's point answers to it (kNamedPointPrefix).
        bool shown = false;
        const std::string typed = equationName(name); // "3D Path" and "3D_Path" would be one in an equation
        auto itself = [&](const std::string& other) { return &other == &nameField; }; // from one to the other is fine
        for (const Sketch& s : part.sketches) if (equationName(sketchName(part, s)) == typed && !itself(s.name)) shown = true;
        for (const Feature& f : part.features) if (equationName(featureName(part, f)) == typed && !itself(f.name) && !(point && f.kind == Kind::Point && f.name == name)) shown = true;
        if (shown) { if (why) *why = name + " is already used."; return false; }
    }
    const std::string was = nameField;
    nameField = name;
    if (point) pointRenamed(part, was, name, kRefPointPrefix + point->id);
    return true;
}

bool isValidVariableName(const std::string& name) {
    if (name.empty() || !identStart(name[0])) return false;
    for (char c : name) if (!(std::isalnum((unsigned char)c) || c == '_')) return false;
    static const std::set<std::string> reserved = {"pi", "sin", "cos", "tan", "asin", "acos", "atan", "sqrt", "abs", "floor", "ceil", "round", "pow", "min", "max", "part"};
    return !reserved.count(name);
}

bool equationSamples(const Part& part, const SkEntity& e, std::vector<double>& out, std::string* why, std::vector<double>* zs, const Sketch* sketch) {
    Resolver r{part};
    std::string error;
    auto say = [&](const std::string& text) { if (why) *why = text; return false; };
    // Where it sits: its Location, X, Y and Z as expressions, from a point of its sketch when it follows one.
    double move[3] = {0, 0, 0};
    for (int k = 0; k < 3; ++k) {
        auto it = e.eqParams.find(k == 0 ? "ox" : k == 1 ? "oy" : "oz");
        if (it != e.eqParams.end() && !it->second.empty() && !r.expression(it->second, move[k], error)) return say(std::string("location ") + "XYZ"[k] + ": " + error);
    }
    if (auto at = e.eqParams.find("at"); at != e.eqParams.end() && sketch)
        if (const SkPoint* p = findPoint(*sketch, std::atoi(at->second.c_str()))) { move[0] += p->x; move[1] += p->y; }
    double t0 = 0, t1 = 0;
    if (!r.expression(e.eqT0, t0, error)) return say("start of t: " + error);
    if (!r.expression(e.eqT1, t1, error)) return say("end of t: " + error);
    if (!(t1 > t0)) return say("t has to end above where it starts");
    double t = t0;
    Lookup lookup = [&](const std::string& name, double& v, std::string& err) {
        if (name == "t") { v = t; return true; }
        return r.get(name, v, err);
    };
    // Enough samples that each turn round its start gets about 48, so a helix of many turns stays round.
    int segments = 64;
    std::vector<double> coarse;
    for (int k = 0; k <= 64; ++k) {
        t = t0 + (t1 - t0) * k / 64;
        double x = 0, y = 0;
        if (!evaluate(e.eqX, lookup, x, error)) return say("x: " + error);
        if (!evaluate(e.eqY, lookup, y, error)) return say("y: " + error);
        coarse.push_back(x); coarse.push_back(y);
    }
    double turned = 0;
    for (size_t k = 2; k + 3 < coarse.size(); k += 2) {
        const double ax = coarse[k] - coarse[k - 2], ay = coarse[k + 1] - coarse[k - 1], bx = coarse[k + 2] - coarse[k], by = coarse[k + 3] - coarse[k + 1];
        if (std::hypot(ax, ay) > 1e-12 && std::hypot(bx, by) > 1e-12) turned += std::abs(std::atan2(ax * by - ay * bx, ax * bx + ay * by));
    }
    if (turned > 2.5) segments = std::min(4000, std::max(64, (int)std::ceil(turned / (2 * 3.14159265358979) * 48)));
    // Once a coarse step turns by a lot, the coarse sum undercounts: then more than one turn per step is possible.
    if (turned / 64 > 2.5) segments = 4000;
    out.clear();
    if (zs) zs->clear();
    for (int k = 0; k <= segments; ++k) {
        t = t0 + (t1 - t0) * k / segments;
        double x = 0, y = 0;
        if (!evaluate(e.eqX, lookup, x, error)) return say("x: " + error);
        if (!evaluate(e.eqY, lookup, y, error)) return say("y: " + error);
        out.push_back(x + move[0]);
        out.push_back(y + move[1]);
        if (zs && (!e.eqZ.empty() || move[2] != 0)) {
            double z = 0;
            if (!e.eqZ.empty() && !evaluate(e.eqZ, lookup, z, error)) return say("z: " + error);
            zs->push_back(z + move[2]);
        }
    }
    if (!e.eqZ.empty() && !zs) { // still checked when no one wants the heights
        t = t1;
        double z = 0;
        if (!evaluate(e.eqZ, lookup, z, error)) return say("z: " + error);
    }
    return true;
}

const Measured* useMeasured(const Measured* measured) { return std::exchange(t_measured, measured); }

bool resolveParameters(Part& part, std::string* error, std::vector<MeasureWait>* waits) {
    Resolver r{part};
    t_awaited.clear();
    // A value that failed for want of a measurement stays as it was, for the caller to come back to.
    auto later = [&](const std::string& owner, const std::string& field, const std::string& problem) {
        if (!waits || t_awaited.empty()) return false;
        waits->push_back({owner, field, std::exchange(t_awaited, std::string()), problem});
        return true;
    };
    auto fail = [&](const std::string& where, const std::string& why) {
        if (error) *error = where + ": " + why;
        return false;
    };
    double v;
    std::string why;
    std::set<std::string> names;
    for (const Variable& var : part.variables) {
        if (!isValidVariableName(var.name)) return fail("Variable '" + var.name + "'", "not a valid name");
        if (!names.insert(var.name).second) return fail("Variable " + var.name, "the name is used twice");
        if (!r.get(var.name, v, why)) { if (waits && !t_awaited.empty()) { t_awaited.clear(); continue; } return fail("Variable " + var.name, why); } // what uses it waits
    }
    // Values are gathered first, because the resolver reads the part while evaluating.
    std::vector<std::pair<double*, double>> writes;
    std::vector<std::pair<int*, double>> intWrites;
    for (auto& [key, text] : part.exprs) {
        std::string name = "part." + key;
        if (!r.driven(name, text, v, why)) { if (later("part", key, why)) continue; return fail(name, why); }
        if (key == "scale") writes.push_back({&part.scale, v});
        else if (key == "pxPerMeter") writes.push_back({&part.pxPerMeter, v});
        else return fail(name, "this field doesn't exist");
    }
    for (Feature& f : part.features)
        for (auto& [key, text] : f.exprs) {
            std::string name = f.id + "." + key;
            if (!r.driven(name, text, v, why)) { if (later(f.id, key, why)) continue; return fail(name, why); }
            if (key == "sides") { intWrites.push_back({&f.sides, v}); continue; }
            // A pattern makes whole copies and a blend whole strips: as the user asked, a fraction rounds, half up (2.5 is 3).
            if (wholeField(f, key)) v = roundHalfUp(v);
            double* field = featureField(f, key);
            if (!field) return fail(name, "this field doesn't exist");
            writes.push_back({field, v});
        }
    auto table = [&](TableRows& rows, const std::string& whose, const std::string& owner) {
        bool ok = true;
        TableResolver{r, rows}.all([&](int row, int col, double value) { writes.push_back({&rows[row][col].value, value}); },
                                   [&](int row, int col, const std::string& problem) { CellRef at; at.row = row; at.col = col; return ok = later(owner, "cell " + cellName(at), problem) || fail(whose + " cell " + cellName(at), problem); });
        return ok;
    };
    for (Feature& f : part.features) if (!table(f.table, f.id, f.id)) return false;
    for (Sketch& s : part.sketches) {
        if (!s.offsetExpr.empty()) {
            std::string name = s.id + ".offset";
            if (r.driven(name, s.offsetExpr, v, why)) writes.push_back({&s.offset, v});
            else if (!later(s.id, "offset", why)) return fail(name, why);
        }
        for (SkConstraint& c : s.constraints) {
            if (c.expr.empty()) continue;
            std::string name = s.id + ".d" + std::to_string(c.id);
            if (!r.driven(name, c.expr, v, why)) { if (later(s.id, "d" + std::to_string(c.id), why)) continue; return fail(name, why); }
            writes.push_back({&c.value, v});
        }
        for (SkPolygon& g : s.polygons) {
            if (g.sidesExpr.empty()) continue;
            std::string name = s.id + ".sides" + std::to_string(g.id);
            if (!r.driven(name, g.sidesExpr, v, why)) { if (later(s.id, "sides" + std::to_string(g.id), why)) continue; return fail(name, why); }
            writes.push_back({&g.sides, roundHalfUp(v)});
        }
        for (SkOffset& o : s.offsets) {
            if (o.expr.empty()) continue;
            std::string name = s.id + ".offset" + std::to_string(o.id);
            if (!r.driven(name, o.expr, v, why)) { if (later(s.id, "offset" + std::to_string(o.id), why)) continue; return fail(name, why); }
            writes.push_back({&o.value, v});
        }
        for (SkText& t : s.texts)
            for (auto [key, value, expr] : {std::tuple<const char*, double*, const std::string*>{"height", &t.height, &t.heightExpr}, {"spacing", &t.spacing, &t.spacingExpr},
                                            {"at", &t.at, &t.atExpr}, {"angle", &t.angle, &t.angleExpr}}) {
                if (expr->empty()) continue;
                std::string name = s.id + ".text" + std::to_string(t.id) + "." + key;
                if (!r.driven(name, *expr, v, why)) { if (later(s.id, name.substr(s.id.size() + 1), why)) continue; return fail(name, why); }
                writes.push_back({value, v});
            }
        for (SkPattern& g : s.patterns)
            for (auto [key, value, expr] : {std::tuple<const char*, double*, const std::string*>{"count", &g.count, &g.countExpr}, {"spacing", &g.spacing, &g.spacingExpr},
                                            {"angle", &g.angle, &g.angleExpr}, {"stagger", &g.stagger, &g.staggerExpr}, {"margin", &g.margin, &g.marginExpr},
                                            {"count2", &g.count2, &g.count2Expr}, {"spacing2", &g.spacing2, &g.spacing2Expr}, {"angle2", &g.angle2, &g.angle2Expr}}) {
                if (expr->empty()) continue;
                std::string name = s.id + ".pattern" + std::to_string(g.id) + "." + key;
                if (!r.driven(name, *expr, v, why)) { if (later(s.id, name.substr(s.id.size() + 1), why)) continue; return fail(name, why); }
                if (std::string(key) == "count" || std::string(key) == "count2") {
                    v = roundHalfUp(v);
                    if (v < 1) return fail(name, "must be 1 or more, and this gives " + std::to_string(v));
                }
                writes.push_back({value, v});
            }
        for (SkPattern& g : s.patterns) if (!table(g.rows, s.id + ".pattern" + std::to_string(g.id), s.id)) return false;
        for (SkEntity& e : s.entities) {
            if (e.type != SkType::Equation) continue;
            std::vector<double> samples, zs;
            if (!equationSamples(part, e, samples, &why, &zs, &s)) { if (later(s.id, "equation curve", why)) continue; return fail(s.id, "equation curve: " + why); }
            e.eqSamples = samples; // nothing else reads these while evaluating
            e.eqZs = zs;
        }
    }
    for (auto& [p, value] : writes) *p = value;
    for (auto& [p, value] : intWrites) *p = std::max(3, (int)std::lround(value));
    return true;
}

bool numberWithUnit(const Part& part, const std::string& text, double& out) {
    const char* begin = text.c_str();
    char* end = nullptr;
    while (*begin == ' ') ++begin;
    std::strtod(begin, &end);
    if (end == begin) return false;
    // After the number, only a unit: letters, the degree sign or a micro sign, and spaces.
    bool letters = false;
    for (const char* c = end; *c; ++c) {
        const unsigned char u = (unsigned char)*c;
        if (std::isalpha(u) || u == 0xC2 || u == 0xB0 || u == 0xB5) letters = true;
        else if (u != ' ') return false;
    }
    return letters && evaluateInPart(part, text, out);
}

bool evaluateWithIndex(const Part& part, const std::string& expr, int i, double& out, std::string* error) {
    Resolver r{part};
    Lookup lookup = [&](const std::string& name, double& value, std::string& e) { if (name == "i") { value = i; return true; } return r.get(name, value, e); };
    std::string why;
    const bool ok = evaluate(expr, lookup, out, why);
    if (!ok && error) *error = why;
    return ok;
}

bool evaluateCell(const Part& part, const TableRows& rows, int row, int col, double& out, std::string* error) {
    Resolver r{part};
    TableResolver table{r, rows};
    std::string why;
    for (int k = 0; k < row && k < (int)rows.size(); ++k) // those above first, so a long column filled down never goes deep
        for (int c = 0; c < (int)rows[k].size(); ++c) { double v = 0; std::string unused; table.cell(k, c, v, unused); }
    const bool ok = table.cell(row, col, out, why);
    if (!ok && error) *error = why;
    return ok;
}

bool refreshTable(const Part& part, TableRows& rows, std::string* error) {
    Resolver r{part};
    std::vector<std::pair<double*, double>> writes;
    bool ok = true;
    TableResolver{r, rows}.all([&](int row, int col, double v) { writes.push_back({&rows[row][col].value, v}); },
                               [&](int row, int col, const std::string& why) {
                                   if (ok && error) { CellRef at; at.row = row; at.col = col; *error = "Cell " + cellName(at) + ": " + why; }
                                   ok = false;
                                   return true;
                               });
    for (auto& [p, v] : writes) *p = v;
    return ok;
}

bool evaluateInPart(const Part& part, const std::string& expr, double& out, std::string* error) {
    Resolver r{part};
    std::string why;
    bool ok = r.expression(expr, out, why);
    if (!ok && error) *error = why;
    return ok;
}

bool variableValue(const Part& part, const std::string& name, double& out, std::string* error) {
    Resolver r{part};
    std::string why;
    bool ok = r.get(name, out, why);
    if (!ok && error) *error = why;
    return ok;
}

bool renameVariable(Part& part, const std::string& oldName, const std::string& newName, std::string* error) {
    if (oldName == newName) return true;
    if (!isValidVariableName(newName)) { if (error) *error = "'" + newName + "' isn't a valid name. Use letters, digits and _, starting with a letter."; return false; }
    Variable* target = nullptr;
    for (Variable& v : part.variables) {
        if (v.name == newName) { if (error) *error = newName + " already exists."; return false; }
        if (v.name == oldName) target = &v;
    }
    for (const Configuration& c : part.configs)
        for (const Variable& v : c.vars) if (v.name == newName) { if (error) *error = newName + " already exists in configuration " + c.name + "."; return false; }
    bool inConfigs = false;
    for (const Configuration& c : part.configs) for (const Variable& v : c.vars) inConfigs = inConfigs || v.name == oldName;
    if (!target && !inConfigs) { if (error) *error = oldName + " doesn't exist."; return false; }
    if (target) target->name = newName;
    for (Sketch& s : part.sketches) for (SkFormula& f : s.formulas) if (f.var == oldName) f.var = newName;
    // A configuration's variable: the same name in the other configurations is the same slot to the shared features,
    // so it's renamed with it.
    if (!target || !target->config.empty())
        for (Configuration& c : part.configs) for (Variable& v : c.vars) if (v.name == oldName) v.name = newName;
    forEachExpression(part, [&](std::string& e) { e = mapTokens(e, [&](const std::string& t) { return t == oldName ? newName : t; }); });
    return true;
}

std::string blendSwitchRefusal(const Feature& f) {
    if (f.kind == Kind::Fillet) {
        if (f.blendType == 1) return "A variable fillet has no matching chamfer: a chamfer keeps one size all along.";
        if (f.blendType == 2) return "A face fillet has no matching chamfer: it's set by faces, not edges.";
        if (f.blendType == 3) return "A full round fillet has no matching chamfer: it's set by faces, not edges.";
        return "";
    }
    if (f.kind != Kind::Chamfer) return "Only fillets and chamfers switch.";
    if (f.blendType == 2) return "An angle-distance chamfer has no matching fillet. Make it Distance or Distance-distance first.";
    if (f.blendType == 3) return "An offset face chamfer has no matching fillet. Make it Distance or Distance-distance first.";
    if (!f.planeRefs.empty()) return "A fillet can't cut corners flat. Take them out of the Corners box first.";
    return "";
}

bool switchBlend(Part& part, const std::string& id, std::string* why) {
    for (Feature& f : part.features) {
        if (f.id != id) continue;
        const std::string refusal = blendSwitchRefusal(f);
        if (why) *why = refusal;
        if (!refusal.empty()) return false;
        const bool toChamfer = f.kind == Kind::Fillet;
        if (toChamfer) f.blendType = f.asymmetric ? 1 : 0;
        else { f.asymmetric = f.blendType == 1; f.blendType = 0; }
        f.kind = toChamfer ? Kind::Chamfer : Kind::Fillet;
        const std::string was = toChamfer ? "radius" : "distance", now = toChamfer ? "distance" : "radius";
        for (const char* n : {"", "2"}) {
            if (auto held = f.exprs.extract(was + n)) { held.key() = now + n; f.exprs.insert(std::move(held)); }
            if (auto held = f.annotations.extract(was + n)) { held.key() = now + n; f.annotations.insert(std::move(held)); }
        }
        forEachExpression(part, [&](std::string& e) {
            e = mapTokens(e, [&](const std::string& t) { return t == id + "." + was ? id + "." + now : t == id + "." + was + "2" ? id + "." + now + "2" : t; });
        });
        return true;
    }
    if (why) *why = "That feature is gone.";
    return false;
}

int countVariableUses(const Part& part, const std::string& name) {
    int uses = 0;
    forEachExpression(const_cast<Part&>(part), [&](std::string& e) {
        bool found = false;
        mapTokens(e, [&](const std::string& t) { if (t == name) found = true; return t; });
        if (found) ++uses;
    });
    return uses;
}

} // namespace anvil
