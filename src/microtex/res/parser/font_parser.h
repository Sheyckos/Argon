// Stands in for MicroTeX's own header of this name: see formula_parser.h. Every language pack counts as missing, which
// MicroTeX already handles.
#pragma once
#include "common.h"
#include "fonts/fonts.h"

namespace tex {
class DefaultTeXFontParser {
public:
    inline static const std::string MUFONTID_ATTR = "mufontid", SPACEFONTID_ATTR = "spacefontid";
    DefaultTeXFontParser(const std::string&, const std::string& file) { throw ex_alphabet_registration("no language pack: " + file); }
    void parseFontDescriptions() {}
    void parseExtraPath() {}
    std::map<std::string, std::vector<CharFont*>> parseTextStyleMappings() { return {}; }
    void parseSymbolMappings(std::map<std::string, CharFont*>&) {}
};
} // namespace tex