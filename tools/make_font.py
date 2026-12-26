# Makes Argon Sans: Manrope, with the user's digits stroked from centrelines at Manrope's own stem width, all the same advance.
# Run: ffpython.exe tools\make_font.py <folder of Manrope's static ttfs> <out folder>
# The digits are drawn here from centrelines, so a look is changed by changing the numbers below.
import fontforge, psMat, math, sys, os

CAP = 1440          # Manrope's capital height, which ISO digits share
ADVANCE = 1040      # set from the digits below: every digit's, in every weight, so numbers don't move as they change
SLOT = 1040         # the width of each digit's slot in the user's drawing
SPINE = 651         # a regular digit's width between the centres of its two sides
MID = 0.545 * CAP   # centre of the middle bar of 3 5 6 8 (9 is 6 turned around)
OVERSHOOT = 14      # 0 and 8, round on both ends, look short without it
K = 0.5523          # a circle's, for cubic arcs
DIGITS = "zero one two three four five six seven eight nine".split()


class Draw:
    """Strokes and polygons, joined into one glyph."""
    def __init__(self, font, stem):
        self.s, self.h, self.font = stem, stem / 2, font
        self.parts = fontforge.layer()
        self.lines = []                                        # the centrelines, for the user to edit from

    def stroke(self, path, closed=False):
        self.lines.append((path, closed))
        c = fontforge.contour()
        c.moveTo(*path[0])
        for seg in path[1:]:
            if len(seg) == 2: c.lineTo(*seg)
            else: c.cubicTo(seg[0:2], seg[2:4], seg[4:6])
        c.closed = closed
        l = fontforge.layer(); l += c
        g = self.font.createChar(-1, "tmp"); g.clear(); g.foreground = l
        g.stroke("circular", self.s, cap="butt", join="miter")
        g.removeOverlap()
        for c in g.foreground: self.parts += c

    def poly(self, pts):
        area = sum(a[0] * b[1] - b[0] * a[1] for a, b in zip(pts, pts[1:] + pts[:1]))
        if area > 0: pts = pts[::-1]
        c = fontforge.contour()
        c.moveTo(*pts[0])
        for p in pts[1:]: c.lineTo(*p)
        c.closed = True
        self.parts += c


def arc(p, corner, q):
    """A quarter turn from p to q, around the corner both tangents meet at."""
    return (p[0] + (corner[0] - p[0]) * K, p[1] + (corner[1] - p[1]) * K,
            q[0] + (corner[0] - q[0]) * K, q[1] + (corner[1] - q[1]) * K, q[0], q[1])


def pill(x0, y0, x1, y1):
    r = min(x1 - x0, y1 - y0) / 2
    return [(x0, y0 + r), (x0, y1 - r), arc((x0, y1 - r), (x0, y1), (x0 + r, y1)), (x1 - r, y1),
            arc((x1 - r, y1), (x1, y1), (x1, y1 - r)), (x1, y0 + r), arc((x1, y0 + r), (x1, y0), (x1 - r, y0)),
            (x0 + r, y0), arc((x0 + r, y0), (x0, y0), (x0, y0 + r))]


def right_lobe(x, x1, ytop, ybot, r):
    """From a top arm, round the right, to a bottom arm."""
    return [(x1 - r, ytop), arc((x1 - r, ytop), (x1, ytop), (x1, ytop - r)), (x1, ybot + r),
            arc((x1, ybot + r), (x1, ybot), (x1 - r, ybot)), (x, ybot)]


def earc(cx, cy, rx, ry, a0, a1):
    """An ellipse's arc from angle a0 to a1 (degrees, either way), as cubic segments; the path is at a0 already."""
    segs, n = [], max(1, int(math.ceil(abs(a1 - a0) / 90 - 1e-9)))
    def at(a): return (cx + rx * math.cos(math.radians(a)), cy + ry * math.sin(math.radians(a)))
    def way(a): return (-rx * math.sin(math.radians(a)), ry * math.cos(math.radians(a)))
    for i in range(n):
        p, q = a0 + (a1 - a0) * i / n, a0 + (a1 - a0) * (i + 1) / n
        k = 4 / 3 * math.tan(math.radians(q - p) / 4)
        (px, py), (qx, qy), (u, v), (w, z) = at(p), at(q), way(p), way(q)
        segs.append((px + k * u, py + k * v, qx - k * w, qy - k * z, qx, qy))
    return segs


def eat(cx, cy, rx, ry, a): return (cx + rx * math.cos(math.radians(a)), cy + ry * math.sin(math.radians(a)))


def tangent(cx, cy, rx, ry, p, clockwise):
    """The angle where a line from p touches the ellipse, on the side a path going round it that way leaves or arrives."""
    x, y = (p[0] - cx) / rx, (p[1] - cy) / ry
    d, phi = math.hypot(x, y), math.degrees(math.atan2(y, x))
    beta = math.degrees(math.acos(1 / d))
    return phi + beta if clockwise else phi - beta


# The digits are the user's own outlines and spacing: the filled paths of their Regular and Bold drawings, ten equal
# slots across each drawing, each digit placed in its slot as drawn. Medium and SemiBold thicken the Regular,
# their advance between the two. Edit the drawings and run this again to change them.
ART = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "assets", "source_art", "numbers")


def read_digits(path):
    """{digit: contours}, the advance, and the drawn stroke, all scaled so the 1's height is the cap height."""
    import re
    text = open(path).read()
    width = float(re.search(r'<svg width="([\d.]+)"', text).group(1)); slot = width / 10
    parts = []
    for m in re.finditer(r'<path d="([^"]+)"([^>]*)>', text):
        if "stroke-width" in m.group(2): continue              # the centrelines
        toks = re.findall(r'[MLHVCZ]|-?\d*\.?\d+(?:e-?\d+)?', m.group(1))
        contours, pts, i, cmd, p = [], [], 0, None, (0, 0)
        def num(): nonlocal i; i += 1; return float(toks[i - 1])
        while i < len(toks):
            if toks[i] in "MLHVCZ": cmd = toks[i]; i += 1
            if cmd == "M": p = (num(), num()); contours.append([p]); cmd = "L"
            elif cmd == "L": p = (num(), num()); contours[-1].append(p)
            elif cmd == "H": p = (num(), p[1]); contours[-1].append(p)
            elif cmd == "V": p = (p[0], num()); contours[-1].append(p)
            elif cmd == "C": v = tuple(num() for _ in range(6)); p = v[4:6]; contours[-1].append(v)
        xs = [q[j] for c in contours for q in c for j in range(0, len(q), 2)]
        parts.append((int((min(xs) + max(xs)) / 2 // slot), contours))
    ones = [q[j + 1] for n, cs in parts if n == 1 for c in cs for q in c for j in range(0, len(q), 2)]
    top, base = min(ones), max(ones)
    k = CAP / (base - top)
    out = {n: [] for n in range(10)}
    for n, cs in parts:
        def f(x, y): return ((x - n * slot) * k, (base - y) * k)
        for c in cs:
            ct = fontforge.contour(); ct.moveTo(*f(*c[0]))
            for q in c[1:]:
                if len(q) == 2: ct.lineTo(*f(*q))
                else: ct.cubicTo(f(*q[0:2]), f(*q[2:4]), f(*q[4:6]))
            ct.closed = True
            out[n].append(ct)
    return out, slot * k


REGULAR, BOLD = read_digits(os.path.join(ART, "numbers 0-9.svg")), read_digits(os.path.join(ART, "Bold.svg"))


def stem_of(outlines):
    """The 1's stem width: its two vertical sides."""
    xs = sorted(set(round(q.x) for c in outlines[1] for q in c))
    return xs[-1] - xs[-2]


def digit_set(s):
    """The outlines, advance and thickening for the weight whose stem is s."""
    r, b = stem_of(REGULAR[0]), stem_of(BOLD[0])
    if s >= 240: return BOLD[0], BOLD[1], 0
    t = min(1, max(0, (s - 149) / (246 - 149)))
    return REGULAR[0], REGULAR[1] + t * (BOLD[1] - REGULAR[1]), t * (b - r)


def draw(n, font, s):
    outlines, adv, grow = digit_set(s)
    d = Draw(font, s)
    for c in outlines[n]: d.parts += c.dup()
    g = font.createChar(-1, "digit%d" % n); g.clear(); g.foreground = d.parts
    g.removeOverlap(); g.correctDirection()
    x0, y0, x1, y1 = g.boundingBox()
    if grow > 1:
        g.changeWeight(grow, "auto", 0, 0, "retain")
        b = g.boundingBox()                                    # the drawn height kept; across it grows on both sides
        g.transform(psMat.compose(psMat.translate(0, -b[1]), psMat.compose(psMat.scale(1, (y1 - y0) / (b[3] - b[1])), psMat.translate(0, y0))))
        g.removeOverlap(); g.correctDirection()
    g.simplify(1.5, ("mergelines", "ignoreslopes")); g.addExtrema("all")
    dx = (adv - REGULAR[1]) / 2 if grow > 1 else 0             # in between weights: centred in the wider slot
    if n in (0, 9):                                            # drawn against the drawing's edges: centred, so 90 and 00 don't touch
        b = g.boundingBox(); dx = (adv - (b[2] - b[0])) / 2 - b[0]
    g.transform(psMat.translate(dx, 0))
    g.round(); g.removeOverlap(); g.correctDirection()
    def place(x, y): return (x + dx, y)
    lines = [([place(*p) if len(p) == 2 else place(*p[0:2]) + place(*p[2:4]) + place(*p[4:6]) for p in path], c) for path, c in d.lines]
    return g.foreground.dup(), lines


def finish(d, font, left, right):
    """The drawing as a glyph's outline, between its side margins. Returns it and the advance."""
    g = font.createChar(-1, "sym"); g.clear(); g.foreground = d.parts
    g.removeOverlap(); g.correctDirection()
    b = g.boundingBox()
    g.transform(psMat.translate(left - b[0], 0))
    g.round(); g.addExtrema("all"); g.removeOverlap(); g.correctDirection()
    return g.foreground.dup(), round(b[2] - b[0] + left + right)


def symbols(font, stem, t):
    """The symbols Manrope lacks. t: the thickness of its + and -. Gives (codes, outline, advance)."""
    # Century Gothic's diameter sign: a true circle, with a slash well past it on both ends.
    d = Draw(font, stem)
    c, a = CAP / 2, math.radians(49.7)
    r, reach = c + 30 - stem / 2, 0.658 * (CAP + 60)
    d.stroke(pill(-r, c - r, r, c + r), True)
    x, y = reach * math.cos(a), reach * math.sin(a)
    d.stroke([(-x, c - y), (x, c + y)])
    yield (0xD8, 0x2300, 0x2205), finish(d, font, 70, 70)

    h = t / 2
    def lines(*paths):
        d = Draw(font, t)
        for path, closed in paths: d.stroke(path, closed)
        return finish(d, font, 120, 120)
    yield (0x2220,), lines(([(1050, h), (0, h), (800, 1050)], False))                                   # angle
    yield (0x22A5,), lines(([(0, h), (1000, h)], False), ([(500, h), (500, 1100)], False))              # perpendicular
    yield (0x2225,), lines(([(0, 0), (0, CAP)], False), ([(340, 0), (340, CAP)], False))                # parallel
    yield (0x2334,), lines(([(0, 800), (0, h), (1100, h), (1100, 800)], False))                         # counterbore
    yield (0x2335,), lines(([(0, 1000), (560, t), (1120, 1000)], False))                                # countersink
    yield (0x21A7,), lines(([(0, CAP - h), (900, CAP - h)], False), ([(450, CAP - h), (450, t)], False),
                           ([(50, 520), (450, t * 0.8), (850, 520)], False))                            # depth
    x, c, y = 721 - h * math.sqrt(2), 385, 630                                                         # both ways, as Manrope's arrows
    yield (0x2194,), lines(([(-x, y), (x, y)], False), ([(c - x, y + c), (-x, y), (c - x, y - c)], False), ([(x - c, y + c), (x, y), (x - c, y - c)], False))
    yield (0x2312,), lines(([(0, 300), arc((0, 300), (0, 850), (550, 850)), arc((550, 850), (1100, 850), (1100, 300))], False))  # arc


ICON = 1400         # every icon's advance, so they line up in a column
REACH = 580         # an icon's outer half size, the same in every weight: only the inside gets tighter


def icons(font, stem, t):
    """Interface signs, all centred on the middle of a capital. Gives (codes, outline, advance)."""
    t = 126 + 0.6 * (t - 126)                                  # a bold icon needs less weight than a bold letter, or its inside clogs
    h, M = t / 2, REACH
    def icon(code, *steps):
        d = Draw(font, t)
        for step in steps: step(d)
        shape, w = finish(d, font, 0, 0)
        g = font.createChar(-1, "sym"); g.clear(); g.foreground = shape
        b = g.boundingBox()
        g.transform(psMat.translate(round((ICON - w) / 2), round(CAP / 2 - (b[1] + b[3]) / 2)))
        return (code,), (g.foreground.dup(), ICON)
    def line(*pts): return lambda d: d.stroke(list(pts))
    def loop(*pts): return lambda d: d.stroke(list(pts), True)
    def solid(*pts): return lambda d: d.poly(list(pts))
    def disc(r, hole=0, x=0, y=0):                             # true circles, instead of a stroked one's approximations
        def step(d):
            for radius, inside in ((r, False), (hole, True)):
                if radius <= 0: continue
                path = pill(x - radius, y - radius, x + radius, y + radius)
                c = fontforge.contour(); c.moveTo(*path[0])
                for q in path[1:]:
                    if len(q) == 6: c.cubicTo(q[0:2], q[2:4], q[4:6])
                c.closed = True
                if inside: c.reverseDirection()
                d.parts += c
        return step
    def turn(sign):                                            # sign 1: clockwise
        r, first, last = M - h - 30, -50, -350
        def at(deg, radius=r): return (sign * radius * math.cos(math.radians(deg)), radius * math.sin(math.radians(deg)))
        n = 4; step = (last - first) / n; k = 4 / 3 * math.tan(math.radians(-step) / 4) * r
        def way(deg): return (sign * math.sin(math.radians(deg)), -math.cos(math.radians(deg)))
        path = [at(first)]
        for i in range(n):
            a, b = first + i * step, first + (i + 1) * step
            (ax, ay), (bx, by), (u, v), (p, q) = at(a), at(b), way(a), way(b)
            path.append((ax + u * k, ay + v * k, bx - p * k, by - q * k, bx, by))
        (x, y), (u, v), half = at(last), (0, -1), 150 + 0.8 * t      # the head points straight down
        tip = half * 1.3
        head = [(x - v * half, y + u * half), (x + u * tip, y + v * tip), (x + v * half, y - u * half)]
        back = (x + u * 10, y + v * 10)                        # a touch past the base, so the two join into one outline
        path.append(back)
        return line(*path), solid(*head)

    q = (430 + 0.15 * t) * math.sqrt(0.5)                      # where a tangent's line touches its circle
    c = 290                                                    # an arrow head's reach, the same in every arrow
    yield icon(0x25CB, disc(M, M - t))                                                                  # circle
    yield icon(0x25CF, disc(M))
    yield icon(0x25CE, disc(M, M - t), disc(0.66 * (M - t), 0.66 * (M - t) - 0.85 * t))                                          # concentric
    yield icon(0x2313, disc(430, 430 - t), line((q - 470, q + 470), (q + 470, q - 470)))  # tangent
    yield icon(0x232F, line((-M, 0), (M, 0)), line((-320, 370), (320, 370)), line((-320, -370), (320, -370)))     # symmetric
    yield icon(0x2713, line((-520, -10), (-150, -380), (520, 400)))                                     # check
    yield icon(0x2715, line((-430, -430), (430, 430)), line((-430, 430), (430, -430)))                  # cross
    e = M + 90 - h * math.sqrt(3); w = 0.8 * t; low = h + 60                                            # warning
    high = e * math.sqrt(3) - t - math.sqrt(3) * (w / 2 + 50)
    yield icon(0x26A0, loop((-e, 0), (0, e * math.sqrt(3)), (e, 0)), solid((-w / 2, low), (w / 2, low), (w / 2, low + w), (-w / 2, low + w)),
               solid((-w / 2, low + w + 60), (w / 2, low + w + 60), (w / 2, high), (-w / 2, high)))
    e, f = 470, 815                                                                                     # half side, height
    yield icon(0x25B2, solid((-e, 0), (e, 0), (0, f)))
    yield icon(0x25BC, solid((-e, f), (e, f), (0, 0)))
    yield icon(0x25C0, solid((f, -e), (f, e), (0, 0)))
    yield icon(0x25B6, solid((0, -e), (0, e), (f, 0)))
    e = M + 20 - h * math.sqrt(3)                                                                       # triangles
    yield icon(0x25B3, loop((-e, 0), (0, e * math.sqrt(3)), (e, 0)))
    e = M + 50 - h * math.sqrt(2)                                                                       # quads
    yield icon(0x25C7, loop((-e, 0), (0, e), (e, 0), (0, -e)))
    e = M - 60 - h                                                                                      # square
    yield icon(0x25A1, loop((-e, -e), (-e, e), (e, e), (e, -e)))
    yield icon(0x21BB, *turn(1))
    yield icon(0x21BA, *turn(-1))
    e = 0.575 * stem                                                                                    # three dots, as Manrope's period
    yield icon(0x22EE, *[solid((-e, y - e), (e, y - e), (e, y + e), (-e, y + e)) for y in (-430, 0, 430)])
    yield icon(0x21E7, loop((0, 520), (-460, 60), (-200, 60), (-200, -480), (200, -480), (200, 60), (460, 60)))   # shift
    yield icon(0x23CE, line((M - h, 480), (M - h, -120), (-M + 90, -120)), line((-M + 90 + c, -120 + c), (-M + 90, -120), (-M + 90 + c, -120 - c)))  # enter
    yield icon(0x232B, loop((-560, 0), (-170, 400), (560, 400), (560, -400), (-170, -400)),             # backspace
               line((5, -185), (375, 185)), line((5, 185), (375, -185)))
    tip = M - t - 90 - h * math.sqrt(2)                                                                 # tab
    yield icon(0x21E5, line((-M, 0), (tip, 0)), line((tip - c, c), (tip, 0), (tip - c, -c)), line((M - h, -400), (M - h, 400)))


def marks(font, stem, dot):
    """The comma, quotes and apostrophe, tapered and cut flat. dot: the period's side. Gives (name, outline, advance, x of the comma's top)."""
    def shape(points, bow=0):                                  # down the right side, then up the left, both bowed to the right
        d = Draw(font, stem)
        (ax, ay), (bx, by), (cx, cy), (ex, ey) = points        # top left, top right, bottom right, bottom left
        c = fontforge.contour()
        def side(x0, y0, x1, y1):
            k = ((x0 + x1) / 2 + bow * 2, (y0 + y1) / 2)
            c.cubicTo((x0 + (k[0] - x0) * 2 / 3, y0 + (k[1] - y0) * 2 / 3), (x1 + (k[0] - x1) * 2 / 3, y1 + (k[1] - y1) * 2 / 3), (x1, y1))
        c.moveTo(ax, ay); c.lineTo(bx, by)
        side(bx, by, cx, cy) if bow else c.lineTo(cx, cy)
        c.lineTo(ex, ey)
        if bow: side(ex, ey, ax, ay)
        c.closed = True
        d.parts += c
        return d
    # Between Pilatus's comma (a parallelogram with flat ends) and Century Gothic's (a wedge, its ends square to its lean).
    long = 400 + 0.8 * (dot - 171)
    w, low, lean, tilt = 0.96 * dot, 0.68 * 0.96 * dot, 0.40 * long, 0.2
    d = shape([(0, dot + tilt * w / 2), (w, dot - tilt * w / 2), (w / 2 - lean + low / 2, dot - long - tilt * low / 2), (w / 2 - lean - low / 2, dot - long + tilt * low / 2)])
    outline, wide = finish(d, font, 90, 120)
    yield "comma", outline, wide, 90 + max(lean + low / 2, w / 2)
    # The typed ones: straight wedges. The curly ones: upright at the top, then bending to a fine tip cut square to its
    # lean, the left one the right one's mirror. Both as wide, since Argon draws a typed one as the curly one its place calls for.
    W = 150 + 0.85 * (stem - 149); w, H = 0.52 * W, 430 + 0.4 * (stem - 149)
    top, lean, gap, phi = CAP + 40, 0.27 * H, W + 125, math.radians(20)
    dx, dy = -math.sin(phi), -math.cos(phi)                    # where the tip points
    ex, ey = W / 2 - lean, top - H
    tips = [(ex + side * dy * -w / 2, ey + side * dx * w / 2) for side in (-1, 1)]     # left, right
    def edge(c, p, q, down):
        a, b = (p[0], p[1] - 0.42 * H), (q[0] - dx * 0.35 * H, q[1] - dy * 0.35 * H)
        c.cubicTo(a, b, q) if down else c.cubicTo(b, a, p)
    c = fontforge.contour(); c.moveTo(0, top); c.lineTo(W, top); edge(c, (W, top), tips[1], True); c.lineTo(*tips[0]); edge(c, (0, top), tips[0], False); c.closed = True
    def copies(contour, n, flip):
        d = Draw(font, stem)
        for k in range(n):
            g = font.createChar(-1, "sym"); g.clear(); l = fontforge.layer(); l += contour.dup(); g.foreground = l
            g.transform(psMat.compose(psMat.translate(k * gap, 0), psMat.scale(-1 if flip else 1, 1)))
            for o in g.foreground: d.parts += o
        return d
    straight = fontforge.contour(); straight.moveTo(0, top)
    for q in ((W, top), ((W + 1.25 * w) / 2, top - H * 0.95), ((W - 1.25 * w) / 2, top - H * 0.95)): straight.lineTo(*q)
    straight.closed = True
    for n, names in ((1, ("quotesingle", "quoteleft", "quoteright")), (2, ("quotedbl", "quotedblleft", "quotedblright"))):
        across = W + gap * (n - 1) + lean + 170
        for name, contour, flip in zip(names, (straight, c, c), (False, True, False)):
            outline, wide = finish(copies(contour, n, flip), font, 0, 0)
            g = font.createChar(-1, "sym"); g.clear(); g.foreground = outline
            g.transform(psMat.translate(round((across - wide) / 2), 0)); g.round()
            yield name, g.foreground.dup(), round(across), 0


LIGATURES = {"lessequal": ("less", "equal"), "greaterequal": ("greater", "equal"), "notequal": ("exclam", "equal"),
             "plusminus": ("plus", "slash", "hyphen")}


def make(src, out, weight):
    f = fontforge.open(os.path.join(src, "Manrope-%s.ttf" % weight))
    xs = [q.x for q in f["one"].foreground[0]]
    stem = max(xs) - sorted(set(xs))[1]                        # Manrope's own stem, from its 1
    scratch = fontforge.font(); scratch.em = f.em
    drawn = []
    global ADVANCE
    ADVANCE = round(digit_set(stem)[1])                        # each weight's own digit advance, from the drawings
    shapes = [draw(n, scratch, stem) for n in range(10)]
    for n, name in enumerate(DIGITS):
        shape, lines = shapes[n]
        drawn.append((n, shape, lines))
        shape.is_quadratic = True
        for target in (name, name + ".tf"):
            g = f[target]
            kept = [p for p in g.getPosSub("*") if p[1] == "Substitution"]
            g.removePosSub("*")                                # kerning would undo the equal widths
            g.clear(); g.foreground = shape; g.width = ADVANCE; g.ttinstrs = b""
            for p in kept: g.addPosSub(p[0], p[2])
            g.round()
    box = f["minus"].boundingBox()
    for codes, (shape, width) in [*symbols(scratch, stem, box[3] - box[1]), *icons(scratch, stem, box[3] - box[1])]:
        shape.is_quadratic = True
        for code in codes:
            g = f.createChar(code)
            g.clear(); g.foreground = shape; g.width = width; g.ttinstrs = b""
            g.round()
    dot = f["period"].boundingBox()
    for name, shape, width, at in marks(scratch, stem, dot[2] - dot[0]):
        shape.is_quadratic = True
        g = f[name]
        g.clear(); g.foreground = shape; g.width = width; g.ttinstrs = b""
        g.round()
        if name == "comma":                                    # a period over it, as high as the colon's
            g = f["semicolon"]; upper = [r for r in g.references if r[0] == "period"][0][1][5]
            g.clear(); g.width = width + 20; g.ttinstrs = b""
            g.addReference("comma", psMat.translate(20, 0))
            g.addReference("period", psMat.translate(round(20 + at - (dot[0] + dot[2]) / 2), upper))
    for g in f.glyphs():                                       # Manrope's letters overlap themselves; Argon's sketch text needs single outlines
        if g.references:                                       # oe is o and e, overlapping: one outline, where an accent on a letter can stay linked
            linked = list(g.references); g.unlinkRef()
            if not g.selfIntersects(): g.foreground = fontforge.layer(); g.references = linked
        if not len(g.foreground): continue
        kept = g.foreground.dup()
        for slack in (0, 1, 2, 3, 4):                          # rounding can cross two near points again: then with fewer points
            g.foreground = kept.dup()
            g.removeOverlap()
            if slack: g.simplify(slack, ("mergelines", "ignoreslopes"))
            g.round(); g.removeOverlap(); g.round(); g.correctDirection(); g.ttinstrs = b""
            if not g.selfIntersects(): break
        else: print("  still crossing:", g.glyphname)
    # Typed as several keys and shown as one sign. Dear ImGui ignores these: they work in apps that shape their text.
    liga = [s for l in f.gsub_lookups if "'liga'" in l for s in f.getLookupSubtables(l)][0]
    for name, typed in LIGATURES.items(): f[name].addPosSub(liga, typed)
    family = "Argon Sans"
    plain = weight in ("Regular", "Bold")
    f.fontname, f.familyname, f.fullname = "ArgonSans-" + weight, family, "%s %s" % (family, weight)
    names = {"Family": family if plain else "%s %s" % (family, weight), "SubFamily": weight if plain else "Regular",
             "Fullname": f.fullname, "PostScriptName": f.fontname, "UniqueID": "ArgonSans-" + weight,
             "Preferred Family": family, "Preferred Styles": weight}
    for key, value in names.items(): f.appendSFNTName("English (US)", key, value)
    path = os.path.join(out, "ArgonSans-%s.ttf" % weight)
    f.generate(path, flags=("opentype", "dummy-dsig"))
    t = fontforge.open(path)                                   # what was written, not what was meant
    print(weight, "stem", stem, "em", t.em, "hhea", t.hhea_ascent, t.hhea_descent, "glyphs", len(list(f.glyphs())), len(list(t.glyphs())),
          "widths", {t[n].width for n in DIGITS})
    extra = [t[fontforge.nameFromUnicode(u)] if fontforge.nameFromUnicode(u) in t else next(g for g in t.glyphs() if g.unicode == u) for u in (0xD8, 0x2300, 0x2205, 0x2220, 0x22A5, 0x2225, 0x2334, 0x2335, 0x21A7, 0x25A1, 0x2312, 0x2194, 0x25CB, 0x25CF, 0x25CE, 0x2313, 0x232F, 0x2713, 0x2715, 0x26A0, 0x25B2, 0x25BC, 0x25C0, 0x25B6, 0x25B3, 0x25C7, 0x21BB, 0x21BA, 0x22EE, 0x21E7, 0x23CE, 0x232B, 0x21E5)]
    for g in extra: print("  ", hex(g.unicode), "w", g.width, [round(v) for v in g.boundingBox()], "contours", len(g.foreground), "self-crossing", g.selfIntersects())
    for n in LIGATURES: print("  ", n, [p[2:] for p in t[n].getPosSub("*") if p[1] == "Ligature"])
    for n in DIGITS: print("  ", n, [round(v) for v in t[n].boundingBox()], "contours", len(t[n].foreground), "points", sum(len(c) for c in t[n].foreground), "self-crossing", t[n].selfIntersects())


os.makedirs(sys.argv[2], exist_ok=True)
for weight in ("Regular", "Medium", "SemiBold", "Bold"): make(sys.argv[1], sys.argv[2], weight)
