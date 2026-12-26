// Stands in for MicroTeX's own header of this name, ahead of it on the include path. The real one reads XML language
// packs with tinyxml2; Anvil ships none (they're GPL), so it needs neither.
#pragma once
#include "atom/atom_basic.h"
#include "common.h"

namespace tex {
class TeXSymbolParser {                                    // beyond its names, which error messages use, only for packs
public:
    inline static const std::string RESOURCE_NAME = "TeXSymbols.xml", TYPE_ATTR = "type", DELIMITER_ATTR = "del";
    TeXSymbolParser(const std::string&) {}
    void readSymbols(std::map<std::string, sptr<SymbolAtom>>&) {}
};
class TeXFormulaSettingParser {
public:
    TeXFormulaSettingParser(const std::string&) {}
    void parseSymbol2Formula(std::map<int, std::string>&, std::map<int, std::string>&) {}
    void parseSymbol(std::map<int, std::string>&, std::map<int, std::string>&) {}
};
} // namespace tex