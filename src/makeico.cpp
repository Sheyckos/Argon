// Build helper: draws an SVG at the sizes Windows shows a program's icon at, and writes them as one .ico file for
// the exe. makeico <in.svg> <out.ico> [fit]. It uses the app's own SVG renderer, so the icon matches the ones in the app.
// fit: cropped to what the SVG draws (svgFitToDrawing).
#include "svgicon.h"

#include <cstdio>
#include <fstream>
#include <iterator>
#include <string>
#include <vector>

int main(int argc, char** argv) {
    if (argc != 3 && !(argc == 4 && std::string(argv[3]) == "fit")) { std::fprintf(stderr, "usage: makeico <in.svg> <out.ico> [fit]\n"); return 2; }
    std::ifstream in(argv[1], std::ios::binary);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    if (argc == 4) text = svgFitToDrawing(text);
    std::vector<unsigned char> ico;
    if (!svgToIco(text, ico)) { std::fprintf(stderr, "makeico: %s isn't an SVG\n", argv[1]); return 1; }
    std::ofstream file(argv[2], std::ios::binary);
    file.write((const char*)ico.data(), (std::streamsize)ico.size());
    return file ? 0 : 1;
}
