// Pattern tables edited as a spreadsheet: cell names, filling down, pasting from Excel, and formulas that follow their
// cells when rows and columns go. Working the cells out is in params.cpp (TableResolver).
#include "model.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>

namespace anvil {
namespace {
bool wordy(char c) { return std::isalnum((unsigned char)c) || c == '_' || c == '.'; }

// A number as it's written inside a formula.
std::string numberIn(double v) {
    char b[40];
    std::snprintf(b, sizeof b, "%.15g", v);
    return v < 0 ? "(" + std::string(b) + ")" : b;
}

// Rewrites the cells of a formula: `one` for a cell, `range` for A1:B5, leaving names, numbers and variables alone.
std::string mapCells(const Part& part, const std::string& text, const std::function<std::string(const CellRef&)>& one, const std::function<std::string(const CellRef&, const CellRef&)>& range) {
    std::string out;
    for (size_t i = 0; i < text.size();) {
        CellRef a, b;
        const size_t end = cellRefAt(text, i, &a);
        if (end != i) {
            const size_t colon = text.find_first_not_of(' ', end);
            if (colon != std::string::npos && text[colon] == ':') {
                const size_t second = text.find_first_not_of(' ', colon + 1);
                const size_t last = second == std::string::npos ? second : cellRefAt(text, second, &b);
                if (second != std::string::npos && last != second) { out += range(a, b); i = last; continue; }
            }
            const std::string name = text.substr(i, end - i);
            out += name.find('$') == std::string::npos && variableNamed(part, name) ? name : one(a);
            i = end;
        } else if (wordy(text[i])) while (i < text.size() && wordy(text[i])) out += text[i++]; // a whole name or number
        else out += text[i++];
    }
    return out;
}

// A row (or column) removed: formulas on it take its values, those past it move up. `at` is the number a cell goes by there.
void removeLine(const Part& part, TableRows& rows, int gone, int CellRef::* at) {
    refreshTable(part, rows); // the values taken are today's
    const TableRows was = rows;
    int CellRef::* across = at == &CellRef::row ? &CellRef::col : &CellRef::row;
    auto value = [&](const CellRef& r) { return r.row < (int)was.size() && r.col < (int)was[r.row].size() ? numberIn(was[r.row][r.col].value) : cellName(r); };
    auto one = [&](const CellRef& r) {
        if (r.*at == gone) return value(r);
        CellRef moved = r;
        if (r.*at > gone) --(moved.*at);
        return cellName(moved);
    };
    auto range = [&](const CellRef& first, const CellRef& second) {
        CellRef a = first, b = second;
        if (a.*at > b.*at) std::swap(a, b);
        if (a.*at == gone && b.*at == gone) { // all of it goes: its values, one by one
            std::string list;
            for (int k = std::min(a.*across, b.*across); k <= std::max(a.*across, b.*across); ++k) { CellRef c = a; c.*across = k; list += (list.empty() ? "" : ", ") + value(c); }
            return list;
        }
        if (a.*at > gone) --(a.*at);
        if (b.*at >= gone) --(b.*at);
        return cellName(a) + ":" + cellName(b);
    };
    if (at == &CellRef::row) rows.erase(rows.begin() + gone);
    else for (auto& row : rows) if (gone < (int)row.size()) row.erase(row.begin() + gone);
    for (auto& row : rows) for (TableCell& c : row) if (!c.expr.empty()) c.expr = mapCells(part, c.expr, one, range);
}

// Keeps a change only if it breaks no cell. A table that already had a bad one is let through, so it can be put right.
bool settle(const Part& part, TableRows& rows, TableRows& next, std::string* why) {
    TableRows before = rows;
    std::string problem;
    if (!refreshTable(part, next, &problem) && refreshTable(part, before)) { if (why) *why = problem; return false; }
    rows = next;
    return true;
}
} // namespace

size_t cellRefAt(const std::string& text, size_t at, CellRef* out) {
    size_t i = at;
    CellRef r;
    if (i < text.size() && text[i] == '$') { r.fixCol = true; ++i; }
    const size_t letters = i;
    int col = 0;
    for (; i < text.size() && std::isalpha((unsigned char)text[i]); ++i) { if (i - letters >= 2) return at; col = col * 26 + std::toupper((unsigned char)text[i]) - 'A' + 1; }
    if (i == letters) return at;
    if (i < text.size() && text[i] == '$') { r.fixRow = true; ++i; }
    const size_t digits = i;
    int row = 0;
    for (; i < text.size() && std::isdigit((unsigned char)text[i]); ++i) { if (i - digits >= 5) return at; row = row * 10 + (text[i] - '0'); }
    if (i == digits || row == 0) return at;
    if (i < text.size() && (wordy(text[i]) || text[i] == '$' || text[i] == '(')) return at; // part of a longer name, or a function
    r.row = row - 1; r.col = col - 1;
    if (out) *out = r;
    return i;
}

std::string columnName(int col) {
    std::string out;
    for (++col; col > 0; col = (col - 1) / 26) out.insert(out.begin(), (char)('A' + (col - 1) % 26));
    return out;
}
std::string cellName(const CellRef& r) { return (r.fixCol ? "$" : "") + columnName(r.col) + (r.fixRow ? "$" : "") + std::to_string(r.row + 1); }
bool variableNamed(const Part& part, const std::string& name) { return std::any_of(part.variables.begin(), part.variables.end(), [&](const Variable& v) { return v.name == name; }); }

TableCell cellFromText(const Part& part, const std::string& typed) {
    std::string text;
    for (size_t i = 0; i < typed.size(); ++i) { // Excel's thousands are often parted by spaces that aren't plain ones
        if (typed.compare(i, 2, "\xC2\xA0") == 0) { text += ' '; ++i; }
        else if (typed.compare(i, 3, "\xE2\x80\xAF") == 0) { text += ' '; i += 2; }
        else if (typed.compare(i, 3, "\xE2\x88\x92") == 0) { text += '-'; i += 2; }
        else text += typed[i];
    }
    auto trimmed = [](const std::string& t) { const size_t a = t.find_first_not_of(" \t\r"), b = t.find_last_not_of(" \t\r"); return a == std::string::npos ? std::string() : t.substr(a, b - a + 1); };
    text = trimmed(text);
    if (!text.empty() && text[0] == '=') text = trimmed(text.substr(1));
    TableCell cell;
    // Only the signs of a number: read as one. A lone comma is its decimal point, as in French; with both, the last is.
    std::string number = text;
    const bool percent = !number.empty() && number.back() == '%';
    if (percent) number = trimmed(number.substr(0, number.size() - 1));
    if (!number.empty() && number.find_first_not_of("0123456789.,+-eE ") == std::string::npos) {
        const size_t gap = number.find(' ');
        if (gap == std::string::npos || number.find_first_of("+-", 1) == std::string::npos) number.erase(std::remove(number.begin(), number.end(), ' '), number.end());
        const size_t comma = number.rfind(','), dot = number.rfind('.');
        const bool decimalComma = comma != std::string::npos && (dot == std::string::npos ? number.find(',') == comma : comma > dot);
        number.erase(std::remove(number.begin(), number.end(), decimalComma ? '.' : ','), number.end());
        std::replace(number.begin(), number.end(), ',', '.');
        char* end = nullptr;
        const double v = std::strtod(number.c_str(), &end);
        if (end && end != number.c_str() && *end == 0 && std::isfinite(v)) { cell.value = percent ? v / 100 : v; return cell; }
    }
    cell.expr = exprToStored(part, formulaInput(text)); // 12,5 * 2 too
    return cell;
}

std::string shiftCells(const Part& part, const std::string& expr, int rows, int cols) {
    auto moved = [&](CellRef r) { if (!r.fixRow) r.row = std::max(0, r.row + rows); if (!r.fixCol) r.col = std::max(0, r.col + cols); return cellName(r); };
    return mapCells(part, expr, moved, [&](const CellRef& a, const CellRef& b) { return moved(a) + ":" + moved(b); });
}

bool addTableRow(const Part& part, TableRows& rows, bool step, std::string* why) {
    if (rows.empty()) return false;
    TableRows next = rows;
    std::vector<TableCell> row = rows.back();
    for (size_t c = 0; c < row.size(); ++c) {
        if (!row[c].expr.empty()) row[c].expr = shiftCells(part, row[c].expr, 1, 0);
        else if (step && rows.size() >= 2 && c < rows[rows.size() - 2].size()) row[c].value += row[c].value - rows[rows.size() - 2][c].value;
    }
    next.push_back(row);
    return settle(part, rows, next, why);
}

bool fillTableDown(const Part& part, TableRows& rows, int row, int col, int last, std::string* why) {
    if (row < 0 || row >= (int)rows.size() || col < 0 || col >= (int)rows[row].size()) return false;
    TableRows next = rows;
    for (int r = row + 1; r <= last; ++r) {
        if (r >= (int)next.size()) { // a new copy: the row above again, its formulas moved on
            next.push_back(next.back());
            for (TableCell& c : next.back()) if (!c.expr.empty()) c.expr = shiftCells(part, c.expr, 1, 0);
        }
        if (col >= (int)next[r].size()) next[r].resize(col + 1);
        next[r][col] = rows[row][col];
        if (!next[r][col].expr.empty()) next[r][col].expr = shiftCells(part, rows[row][col].expr, r - row, 0);
    }
    return settle(part, rows, next, why);
}

bool pasteTable(const Part& part, TableRows& rows, int row, int col, const std::string& text, std::string* why) {
    auto no = [&](const std::string& t) { if (why) *why = t; return false; };
    if (rows.empty() || row < 0 || row > (int)rows.size() || col < 0) return no("Nowhere to paste.");
    const int cols = (int)rows[0].size();
    TableRows next = rows;
    std::vector<std::string> lines;
    for (size_t i = 0; i <= text.size();) { const size_t j = std::min(text.find('\n', i), text.size()); lines.push_back(text.substr(i, j - i)); i = j + 1; }
    while (!lines.empty() && lines.back().find_first_not_of("\r\t ") == std::string::npos) lines.pop_back();
    if (lines.empty()) return no("There's nothing to paste.");
    for (size_t l = 0; l < lines.size(); ++l) {
        const int r = row + (int)l;
        if (r >= (int)next.size()) {
            next.push_back(next.back());
            for (TableCell& c : next.back()) if (!c.expr.empty()) c.expr = shiftCells(part, c.expr, 1, 0);
        }
        int c = col;
        for (size_t i = 0; i <= lines[l].size(); ++c) {
            const size_t j = std::min(lines[l].find('\t', i), lines[l].size());
            const std::string cell = lines[l].substr(i, j - i);
            i = j + 1;
            if (cell.find_first_not_of("\r ") == std::string::npos) continue; // an empty one leaves what's there
            if (c >= cols) return no("That needs more columns than the table has from " + columnName(col) + ". Nothing was pasted.");
            next[r][c] = cellFromText(part, cell);
        }
    }
    std::string problem;
    if (!settle(part, rows, next, &problem)) return no(problem + ". Nothing was pasted.");
    return true;
}

void removeTableRow(const Part& part, TableRows& rows, int row) { if (row >= 0 && row < (int)rows.size()) removeLine(part, rows, row, &CellRef::row); }
void removeTableColumn(const Part& part, TableRows& rows, int col) { if (col >= 0) removeLine(part, rows, col, &CellRef::col); }

size_t assignmentSign(const std::string& text) {
    int depth = 0;
    for (size_t i = 0; i < text.size(); ++i) {
        if (text[i] == '(') ++depth;
        else if (text[i] == ')') --depth;
        else if (text[i] == '=' && depth <= 0) {
            if (i + 1 < text.size() && text[i + 1] == '=') { ++i; continue; }
            if (i == 0 || (text[i - 1] != '<' && text[i - 1] != '>' && text[i - 1] != '!')) return i;
        }
    }
    return std::string::npos;
}
} // namespace anvil
