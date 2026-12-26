// Formulas written on a sketch: what's typed becomes a variable, and is turned into LaTeX to be drawn (mathtext).
#include "model.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <map>
#include <set>

namespace anvil {
namespace {
bool letter(char c) { return std::isalpha((unsigned char)c) || c == '_'; }
bool wordy(char c) { return std::isalnum((unsigned char)c) || c == '_' || c == '.'; }
std::string trim(const std::string& t) {
    const size_t a = t.find_first_not_of(" \t"), b = t.find_last_not_of(" \t");
    return a == std::string::npos ? "" : t.substr(a, b - a + 1);
}

// The same grammar as params.cpp's Parser, kept as a tree instead of worked out.
struct Node {
    char kind = 'n';   // n number, v name, f call, _ negation, + - * / ^, c a comparison (its sign in text)
    std::string text;  // the number, name or function
    std::string unit;  // after a number
    std::vector<Node> kids;
};
struct Reader {
    const std::string& s;
    size_t i = 0;
    std::string why;
    bool fail(const std::string& text) { if (why.empty()) why = text; return false; }
    void skip() { while (i < s.size() && std::isspace((unsigned char)s[i])) ++i; }
    bool at(char c) { skip(); return i < s.size() && s[i] == c; }
    static Node join(char kind, Node a, Node b) { Node n; n.kind = kind; n.kids.push_back(std::move(a)); n.kids.push_back(std::move(b)); return n; }
    bool compare(Node& out) {
        if (!sum(out)) return false;
        skip();
        for (const char* sign : {"<=", ">=", "<>", "!=", "==", "<", ">", "="}) {
            const std::string op = sign;
            if (s.compare(std::min(i, s.size()), op.size(), op) != 0) continue;
            i += op.size();
            Node r;
            if (!sum(r)) return false;
            out = join('c', std::move(out), std::move(r));
            out.text = op;
            return true;
        }
        return true;
    }
    bool sum(Node& out) {
        if (!product(out)) return false;
        while (at('+') || at('-')) { const char op = s[i++]; Node r; if (!product(r)) return false; out = join(op, std::move(out), std::move(r)); }
        return true;
    }
    bool product(Node& out) {
        if (!unary(out)) return false;
        while (at('*') || at('/')) { const char op = s[i++]; Node r; if (!unary(r)) return false; out = join(op, std::move(out), std::move(r)); }
        return true;
    }
    bool unary(Node& out) {
        if (at('-') || at('+')) {
            const char op = s[i++];
            Node r;
            if (!unary(r)) return false;
            if (op == '+') { out = std::move(r); return true; }
            out = {}; out.kind = '_'; out.kids.push_back(std::move(r));
            return true;
        }
        if (!atom(out)) return false;
        if (at('^')) { ++i; Node r; if (!unary(r)) return false; out = join('^', std::move(out), std::move(r)); }
        return true;
    }
    bool atom(Node& out) {
        skip();
        if (i >= s.size()) return fail("the formula ends too early");
        if (s[i] == '(') { ++i; if (!compare(out)) return false; if (!at(')')) return fail("missing )"); ++i; return true; }
        if (std::isdigit((unsigned char)s[i]) || s[i] == '.') {
            const char* begin = s.c_str() + i; char* end = nullptr;
            std::strtod(begin, &end);
            if (end == begin) return fail("bad number");
            out = {}; out.text.assign(begin, (size_t)(end - begin));
            i += end - begin;
            size_t j = i;
            while (j < s.size() && s[j] == ' ') ++j;
            size_t k = j;
            while (k < s.size() && (std::isalpha((unsigned char)s[k]) || (unsigned char)s[k] == 0xC2 || (unsigned char)s[k] == 0xB5 || (unsigned char)s[k] == 0xB0)) ++k;
            if (k > j && (k == s.size() || (!wordy(s[k]) && s[k] != '('))) { out.unit = s.substr(j, k - j); i = k; }
            return true;
        }
        if (!letter(s[i])) return fail(std::string("unexpected '") + s[i] + "'");
        const size_t start = i;
        while (i < s.size() && wordy(s[i])) ++i;
        out = {}; out.kind = 'v'; out.text = s.substr(start, i - start);
        if (!at('(')) return true;
        ++i;
        out.kind = 'f';
        for (char& c : out.text) c = (char)std::tolower((unsigned char)c);
        if (at(')')) { ++i; return true; }
        for (;;) {
            Node a;
            if (!compare(a)) return false;
            out.kids.push_back(std::move(a));
            if (at(',') || at(';')) { ++i; continue; }
            if (at(')')) { ++i; return true; }
            return fail("missing ) after " + out.text);
        }
    }
    bool whole(Node& out) { if (!compare(out)) return false; skip(); return i == s.size() || fail(std::string("unexpected '") + s[i] + "'"); }
};

// Greek letters by name, as typed ("teta" too, as it's written in French), and how LaTeX calls them.
const std::map<std::string, std::string>& greek() {
    static const std::map<std::string, std::string> names = [] {
        std::map<std::string, std::string> m = {{"teta", "\\theta"}, {"epsilon", "\\varepsilon"}, {"phi", "\\varphi"}, {"lamda", "\\lambda"}};
        for (const char* n : {"alpha", "beta", "gamma", "delta", "zeta", "eta", "theta", "iota", "kappa", "lambda", "mu", "nu", "xi", "pi", "rho", "sigma", "tau", "upsilon", "chi", "psi", "omega",
                              "Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi", "Psi", "Omega"}) m[n] = std::string("\\") + n;
        return m;
    }();
    return names;
}
std::string escaped(const std::string& t) {
    std::string out;
    for (char c : t) { if (c == '_') out += "\\_"; else if (c == ' ') out += "\\ "; else if (c != '\\' && c != '{' && c != '}' && c != '$' && c != '%' && c != '#' && c != '&' && c != '^' && c != '~') out += c; }
    return out;
}
std::string word(const std::string& t) {
    auto g = greek().find(t);
    if (g != greek().end()) return g->second;
    return t.size() == 1 ? t : "\\mathit{" + escaped(t) + "}";
}
std::string nameLatex(const Part& part, const std::string& name) {
    if (name.find('.') != std::string::npos) return "\\mathrm{" + escaped(exprToDisplay(part, name)) + "}"; // a field: Sketch1.D2
    size_t cut = name.find('_', 1);
    std::string base = name.substr(0, cut), under = cut == std::string::npos ? "" : name.substr(cut + 1);
    if (cut == std::string::npos) { // v1: the digits go under
        size_t d = name.size();
        while (d > 1 && std::isdigit((unsigned char)name[d - 1])) --d;
        base = name.substr(0, d); under = name.substr(d);
    }
    if (base.empty() || base == "_") return "\\mathrm{" + escaped(name) + "}";
    std::string out = word(base);
    if (under.empty()) return out;
    auto g = greek().find(under);
    return out + "_{" + (g != greek().end() ? g->second : "\\mathrm{" + escaped(under) + "}") + "}";
}
std::string numberLatex(const std::string& text) {
    const size_t e = text.find_first_of("eE");
    if (e == std::string::npos) return text;
    return text.substr(0, e) + "\\cdot 10^{" + std::to_string(std::atoi(text.c_str() + e + 1)) + "}";
}
bool isDegrees(std::string u) { for (char& c : u) c = (char)std::tolower((unsigned char)c); return u == "deg" || u == "degree" || u == "degrees" || u == "\xC2\xB0"; }
std::string unitLatex(const std::string& u) {
    if (u.empty()) return "";
    if (isDegrees(u)) return "^{\\circ}";
    return "\\,\\mathrm{" + (u == "\xC2\xB5m" ? std::string("\\mu m") : escaped(u)) + "}";
}
int rank(const Node& n) { return n.kind == 'c' ? 0 : n.kind == '+' || n.kind == '-' ? 1 : n.kind == '*' ? 2 : n.kind == '_' ? 2 : n.kind == '^' ? 4 : 5; } // a fraction stands by itself
std::string latexOf(const Part& part, const Node& n);
std::string parens(const std::string& t) { return "\\left(" + t + "\\right)"; }
std::string latexAt(const Part& part, const Node& n, int least) { const std::string t = latexOf(part, n); return rank(n) < least ? parens(t) : t; }
std::string latexOf(const Part& part, const Node& n) {
    switch (n.kind) {
    case 'n': return numberLatex(n.text) + unitLatex(n.unit);
    case 'v': return nameLatex(part, n.text);
    case '_': return "-" + latexAt(part, n.kids[0], 2);
    case 'c': return latexOf(part, n.kids[0]) + (n.text == "<=" ? " \\le " : n.text == ">=" ? " \\ge " : n.text == "<>" || n.text == "!=" ? " \\neq " : n.text == "==" ? " = " : " " + n.text + " ") + latexOf(part, n.kids[1]);
    case '+': return latexAt(part, n.kids[0], 1) + "+" + (n.kids[1].kind == '_' ? parens(latexOf(part, n.kids[1])) : latexAt(part, n.kids[1], 1));
    case '-': return latexAt(part, n.kids[0], 1) + "-" + (n.kids[1].kind == '_' ? parens(latexOf(part, n.kids[1])) : latexAt(part, n.kids[1], 2));
    case '*': return latexAt(part, n.kids[0], 2) + " \\cdot " + (n.kids[1].kind == '_' ? parens(latexOf(part, n.kids[1])) : latexAt(part, n.kids[1], 2));
    case '/': return "\\frac{" + latexOf(part, n.kids[0]) + "}{" + latexOf(part, n.kids[1]) + "}";
    case '^': {
        const Node& b = n.kids[0];
        const std::string up = "^{" + latexOf(part, n.kids[1]) + "}";
        if (b.kind == 'v' && b.text.find('.') == std::string::npos) return "{" + latexOf(part, b) + "}" + up;
        return (b.kind == 'n' && b.unit.empty() ? latexOf(part, b) : parens(latexOf(part, b))) + up;
    }
    case 'f': break;
    }
    std::vector<std::string> a;
    for (const Node& k : n.kids) a.push_back(latexOf(part, k));
    if (n.text == "sqrt" && a.size() == 1) return "\\sqrt{" + a[0] + "}";
    if (n.text == "abs" && a.size() == 1) return "\\left|" + a[0] + "\\right|";
    if (n.text == "floor" && a.size() == 1) return "\\left\\lfloor " + a[0] + "\\right\\rfloor ";
    if (n.text == "ceil" && a.size() == 1) return "\\left\\lceil " + a[0] + "\\right\\rceil ";
    if (n.text == "pow" && a.size() == 2) { Node p; p.kind = '^'; p.kids = n.kids; return latexOf(part, p); }
    static const std::map<std::string, std::string> known = {{"sin", "\\sin"}, {"cos", "\\cos"}, {"tan", "\\tan"}, {"asin", "\\arcsin"}, {"acos", "\\arccos"}, {"atan", "\\arctan"}, {"ln", "\\ln"}, {"log", "\\log"}, {"exp", "\\exp"}, {"min", "\\min"}, {"max", "\\max"}};
    auto f = known.find(n.text);
    const std::string head = f != known.end() ? f->second : "\\mathrm{" + escaped(n.text) + "}";
    if (a.size() == 1 && f != known.end() && (n.kids[0].kind == 'v' || n.kids[0].kind == 'n')) return head + " " + a[0];
    std::string list;
    for (const std::string& t : a) list += (list.empty() ? "" : ",\\, ") + t;
    return head + parens(list);
}

bool read(const std::string& expr, Node& out, std::string* why) {
    Reader r{expr};
    if (r.whole(out)) return true;
    if (why) *why = r.why;
    return false;
}
void walk(const Node& n, const std::function<void(const Node&)>& fn) { fn(n); for (const Node& k : n.kids) walk(k, fn); }

// A variable given alone to sin, cos or tan anywhere is an angle, so it's shown with its degree sign.
bool usedAsAngle(const Part& part, const std::string& name) {
    bool yes = false;
    auto look = [&](const std::string& e) {
        if (yes || e.empty() || e.find(name) == std::string::npos) return;
        Node n;
        if (!read(e, n, nullptr)) return;
        walk(n, [&](const Node& k) { if (k.kind == 'f' && (k.text == "sin" || k.text == "cos" || k.text == "tan") && k.kids.size() == 1 && k.kids[0].kind == 'v' && k.kids[0].text == name) yes = true; });
    };
    for (const Variable& v : part.variables) look(v.expr);
    for (const Sketch& s : part.sketches) { for (const SkFormula& f : s.formulas) look(f.expr); for (const SkConstraint& c : s.constraints) look(c.expr); }
    return yes;
}
const Variable* variableOf(const Part& part, const std::string& name) { for (const Variable& v : part.variables) if (v.name == name) return &v; return nullptr; }
} // namespace

std::string formulaInput(const std::string& typed) {
    static const std::vector<std::pair<std::string, std::string>> signs = [] {
        std::vector<std::pair<std::string, std::string>> m = {{"\xC2\xB7", "*"}, {"\xC3\x97", "*"}, {"\xC3\xB7", "/"}, {"\xE2\x88\x92", "-"}, {"\xC2\xB2", "^2"}, {"\xC2\xB3", "^3"}, {"\xE2\x88\x9A", "sqrt"}};
        const char* lower[] = {"alpha", "beta", "gamma", "delta", "epsilon", "zeta", "eta", "theta", "iota", "kappa", "lambda", "mu", "nu", "xi", "omicron", "pi", "rho", "sigma", "sigma", "tau", "upsilon", "phi", "chi", "psi", "omega"};
        for (int k = 0; k < 25; ++k) { const int code = 0x3B1 + k; m.push_back({std::string{(char)(0xC0 | code >> 6), (char)(0x80 | (code & 63))}, lower[k]}); }
        for (auto [code, name] : {std::pair<int, const char*>{0x393, "Gamma"}, {0x394, "Delta"}, {0x398, "Theta"}, {0x39B, "Lambda"}, {0x39E, "Xi"}, {0x3A0, "Pi"}, {0x3A3, "Sigma"}, {0x3A6, "Phi"}, {0x3A8, "Psi"}, {0x3A9, "Omega"}})
            m.push_back({std::string{(char)(0xC0 | code >> 6), (char)(0x80 | (code & 63))}, name});
        return m;
    }();
    std::string t;
    for (size_t i = 0; i < typed.size();) {
        bool found = false;
        for (const auto& [sign, plain] : signs) if (typed.compare(i, sign.size(), sign) == 0) { t += plain; i += sign.size(); found = true; break; }
        if (!found) t += typed[i++];
    }
    // 12,5 is 12.5, as it's written in French. Inside a function's brackets a comma goes between its values.
    std::vector<bool> call;
    for (size_t i = 0; i < t.size(); ++i) {
        if (t[i] == '(') call.push_back(i > 0 && wordy(t[i - 1]));
        else if (t[i] == ')' && !call.empty()) call.pop_back();
        else if (t[i] == ',' && i > 0 && i + 1 < t.size() && std::isdigit((unsigned char)t[i - 1]) && std::isdigit((unsigned char)t[i + 1]) && (call.empty() || !call.back())) t[i] = '.';
    }
    return trim(t);
}

bool splitFormula(const std::string& text, std::string& name, std::string& expr, std::string* why) {
    auto no = [&](const std::string& t) { if (why) *why = t; return false; };
    name.clear();
    const size_t eq = assignmentSign(text); // not the one in if(a = 1, 2, 3), nor a <=
    expr = trim(eq == std::string::npos ? text : text.substr(eq + 1));
    if (eq != std::string::npos) {
        name = trim(text.substr(0, eq));
        if (!isValidVariableName(name)) return no(name.empty() ? "a name is missing before =" : "'" + name + "' can't be a name: use letters, digits and _");
        if (assignmentSign(expr) != std::string::npos) return no("only one = per formula");
    }
    if (expr.empty()) return no(name.empty() ? "type a formula, like F = m * 9.81" : "type what " + name + " is");
    Node n;
    return read(expr, n, why);
}

std::vector<std::string> formulaMissing(const Part& part, const std::string& expr) {
    std::vector<std::string> out;
    Node n;
    if (!read(expr, n, nullptr)) return out;
    walk(n, [&](const Node& k) {
        if (k.kind != 'v' || k.text == "pi" || !isValidVariableName(k.text) || variableOf(part, k.text)) return;
        if (std::find(out.begin(), out.end(), k.text) == out.end()) out.push_back(k.text);
    });
    return out;
}

std::string formulaText(const Part& part, const SkFormula& f) {
    if (f.var.empty()) return exprToDisplay(part, f.expr);
    const Variable* v = variableOf(part, f.var);
    return f.var + " = " + (v ? exprToDisplay(part, v->expr) : "");
}

std::string formulaLatex(const Part& part, const std::string& name, const std::string& expr, int show, std::string* why) {
    Node n;
    std::string problem;
    if (!read(expr, n, &problem)) { if (why) *why = problem; return ""; }
    double value = 0;
    const bool known = evaluateInPart(part, expr, value, &problem);
    if (!known && why) *why = problem;
    const Node& inner = n.kind == '_' ? n.kids[0] : n;
    const bool plain = inner.kind == 'n';
    const bool angle = (!name.empty() && usedAsAngle(part, name)) || (n.kind == 'f' && (n.text == "asin" || n.text == "acos" || n.text == "atan")) || (plain && isDegrees(inner.unit));
    const std::string degrees = angle ? "^{\\circ}" : "", lhs = name.empty() ? "" : nameLatex(part, name) + " = ";
    if (plain && inner.unit.empty()) return lhs + latexOf(part, n) + degrees;
    if (plain) return lhs + latexOf(part, n);
    char b[64];
    std::snprintf(b, sizeof(b), "%.6g", value == 0 ? 0.0 : value);
    const std::string result = known ? "\\mathbf{" + numberLatex(b) + "}" + degrees : "\\,?";
    if (show == 2) return (name.empty() && n.kind == 'v' ? latexOf(part, n) + " = " : lhs) + result;
    return lhs + latexOf(part, n) + (show == 1 ? "" : " = " + result);
}
std::string formulaLatex(const Part& part, const SkFormula& f, std::string* why) {
    if (f.var.empty()) return formulaLatex(part, "", f.expr, f.show, why);
    const Variable* v = variableOf(part, f.var);
    if (v) return formulaLatex(part, f.var, v->expr, f.show, why);
    if (why) *why = f.var + " was deleted from the variables";
    return nameLatex(part, f.var) + " = \\,?";
}

int setFormula(Part& part, const std::string& sketch, const SkFormula& wanted, const std::string& typed, const std::vector<std::pair<std::string, std::string>>& made, std::string* why) {
    auto no = [&](const std::string& t) { if (why) *why = t; return 0; };
    std::string name, expr, problem;
    if (!splitFormula(exprToStored(part, formulaInput(typed)), name, expr, &problem)) return no(problem);
    if (name.empty() && variableOf(part, expr)) { name = expr; expr = variableOf(part, expr)->expr; } // a variable's name alone shows it
    int id = 0;
    auto apply = [&](Part& p) {
        Sketch* s = nullptr;
        for (Sketch& k : p.sketches) if (k.id == sketch) s = &k;
        if (!s) { problem = "its sketch is gone"; return false; }
        for (const auto& [n, e] : made) {
            if (n == name || variableOf(p, n)) continue;
            const std::string text = exprToStored(p, formulaInput(e));
            if (text.empty()) { problem = "give " + n + " a value"; return false; }
            p.variables.push_back({n, text});
        }
        SkFormula* f = nullptr;
        for (SkFormula& k : s->formulas) if (k.id == wanted.id) f = &k;
        const std::string was = f ? f->var : "";
        if (!name.empty()) {
            if (!was.empty() && was != name && !variableOf(p, name) && variableOf(p, was) && !renameVariable(p, was, name, &problem)) return false;
            Variable* v = nullptr;
            for (Variable& k : p.variables) if (k.name == name) v = &k;
            if (v) v->expr = expr;
            else p.variables.push_back({name, expr});
        }
        if (!f) { s->formulas.push_back(wanted); f = &s->formulas.back(); f->id = s->nextId++; }
        else *f = wanted;
        f->var = name;
        f->expr = name.empty() ? expr : "";
        id = f->id;
        double v;
        return evaluateInPart(p, name.empty() ? expr : name, v, &problem);
    };
    // Tried on a copy first: a formula that doesn't work must not stop the part from building.
    Part trial = part;
    if (!apply(trial)) return no(problem);
    Part before = part;
    if (resolveParameters(before, nullptr) && !resolveParameters(trial, &problem)) return no(problem);
    return apply(part) ? id : no(problem);
}
} // namespace anvil