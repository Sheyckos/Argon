// Parametric part: a feature history that rebuilds a B-rep with stable face names.
// The history is the only source of truth; shape, mesh and UVs are always derived from it.
#pragma once
#include "viewcam.h"
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>
#include <TopoDS_Wire.hxx>
#include <gp_Dir.hxx>
#include <gp_Trsf.hxx>
#include <gp_XYZ.hxx>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <mutex>
#include <set>
#include <string>
#include <vector>

struct LoftMaker; // guide.h
struct LoftOptions;
namespace anvil {

// Thicken, Knit and OffsetSurface work on surface bodies (Feature::surface), as SolidWorks' surface tools.
enum class Kind { Fillet, Chamfer, Extrude, Revolve, Plane, Sweep, Loft, Mirror, LinearPattern, CircularPattern, Axis, Draft, Thicken, Knit, OffsetSurface, Boolean, DeleteBody, DeleteFace, SplitLine, Shell, Component, Mate,
                  CurvePattern, SketchPattern, FillPattern, VariablePattern, TablePattern, InsertPart, MoveCopy, ProjectCurve, PlanarSurface, Point, FillSurface, BlendSurface, Measure };
// Every kind that repeats other shapes as copies: their faces are named <feature>/<n>/<root>.
inline bool isRepeatKind(Kind k) {
    return k == Kind::Mirror || k == Kind::LinearPattern || k == Kind::CircularPattern || k == Kind::CurvePattern || k == Kind::SketchPattern ||
           k == Kind::FillPattern || k == Kind::VariablePattern || k == Kind::TablePattern;
}
// The patterns that go in steps of a count (the partial preview's first copy).
inline bool isCountedPattern(Kind k) { return k == Kind::LinearPattern || k == Kind::CircularPattern || k == Kind::CurvePattern; }
// A table cell: its value, and the expression that gives it when there is one (i in it is the copy's number, from 1).
struct TableCell { double value = 0; std::string expr; };
enum class Op { Base, Union, Cut, Intersect, NewBody, Exclude }; // NewBody: stays a separate solid, even where it touches others. Exclude: what only one of the two fills
enum class EdgeMode { Auto, Seam, NoSeam };

// An edge is referenced by the root names of the two faces it joins, never by an index.
struct EdgeRef { std::string a, b; };

// A named value. Any numeric field can hold an expression that uses these. Global (config empty): one value for the
// whole part and every configuration. Otherwise it belongs to that configuration alone and exists only while it's
// active; two configurations may each have one of the same name, never a global's. `group`: the user's group within
// its collection (empty: none). Comments are the user's notes.
struct Variable { std::string name, expr, config, group, comment; };
// A named state of the part, as SolidWorks' configurations: its own variables and which features are suppressed.
// The active one's live in Part::variables (config set) and Feature::suppressed; the others' are kept here until
// switched to. `label`: its group's name in the Variables window, the configuration's name when empty.
struct Configuration { std::string name; std::vector<Variable> vars; std::vector<std::string> suppressed; std::string label; };

// Sketch: points and curves on a plane, kept in place by constraints. Ids are permanent, so the
// faces an extrude makes from a curve keep their names when the sketch changes.
struct SkPoint { int id = 0; double x = 0, y = 0, z = 0; }; // z: only in a 3D sketch (Sketch::space)
enum class SkType { Line, Circle, Arc, Ellipse, Bezier, Nurbs, Equation }; // saved as numbers, so only add at the end
struct SkEntity {
    int id = 0;
    SkType type = SkType::Line;
    int p0 = 0, p1 = 0, p2 = 0; // Line: ends p0, p1. Circle: center p0. Arc: center p0, start p1, end p2, counter-clockwise. Ellipse: center p0, end of one axis p1. Curves: ends p0, p1.
    double r = 1;               // Circle and Arc; the radius of an ellipse's other axis
    bool construction = false;  // helps the sketch but isn't part of the profile
    bool infinite = false;      // a construction line drawn and picked whole across the view, as SolidWorks' centerline-as-axis (skinfinite)
    std::vector<int> ctrl;      // Bezier, Nurbs: the control points between p0 and p1, in order
    std::string eqX, eqY, eqT0, eqT1; // Equation: x(t), y(t), and t's range, as expressions
    std::vector<double> eqSamples;    // Equation: x, y pairs along it, worked out when parameters are resolved
    std::string eqZ;                  // Equation: how far off the sketch along its normal, z(t). Empty: flat. A helix uses it
    std::vector<double> eqZs;         // Equation: z at each sample, when eqZ is set
    int eqShape = 0;                  // Equation: a kSkShape* value. A spiral or helix writes its functions from eqParams
    std::map<std::string, std::string> eqParams; // Equation, spiral or helix: its settings as expressions, by name (skShapeParams)
};
// What an equation curve is: functions typed by hand, or a spiral or helix whose functions follow its settings.
enum { kSkShapeCustom = 0, kSkShapeSpiral = 1, kSkShapeHelix = 2 };
inline bool skHasRadius(SkType t) { return t == SkType::Circle || t == SkType::Arc || t == SkType::Ellipse; }
inline bool skIsFreeCurve(SkType t) { return t == SkType::Bezier || t == SkType::Nurbs || t == SkType::Equation; }
enum class ConType { Coincident, Horizontal, Vertical, Parallel, Perpendicular, Equal, Tangent, PointOnEntity, Midpoint,
                     Concentric, Fix, Distance, HDistance, VDistance, Radius, Angle, Collinear, PointLineDistance, OffsetCurve, OffsetEnd, Symmetric,
                     Intersection, PathLength, FixX, FixY, OnEdge, Leader, AlongZ, FixZ }; // saved as numbers, so only add at the end. Intersection: point a on both curves b and axis.
                                                 // AlongZ, FixZ: 3D sketches only, where Horizontal is along X and Vertical along Y
                                                 // OnEdge: converted curve a sits on reference curve b (shared points; a circle's radius)
                                                 // PathLength: the curves in `path` add up to value long (a is the first)
                                                 // FixX, FixY: as Fix, value and value2 the point's place, holding only that axis
                                                 // Leader: a feature's value on a leader from point a, only made to draw one (app.cpp DimHome), never saved or solved
inline bool skIsFix(ConType t) { return t == ConType::Fix || t == ConType::FixX || t == ConType::FixY || t == ConType::FixZ; }
// 3D annotations: a dimension or a feature's value marked to show in the view outside sketch editing (see Design.md).
enum { kAnnotNone = 0, kAnnotShown = 1, kAnnotHidden = 2 };
// One pair a Symmetric relation holds: a and its mirror image b, two points or two curves of one type (see Design.md,
// "Symmetric"). reversed: a line's or control curve's points pair from opposite ends.
struct SkMirrorPair { int a = 0, b = 0; bool reversed = false; bool operator==(const SkMirrorPair&) const = default; };
struct SkConstraint {
    int id = 0;
    ConType type = ConType::Coincident;
    int a = 0, b = 0;            // point or entity ids, depending on the type. Horizontal and Vertical take a line, or two points
    double value = 0, value2 = 0; // Dimensions use value; Fix uses both as x, y. OffsetCurve: a follows b at this signed distance. OffsetEnd: point a stays square to point b on curve value2
    double value3 = 0;           // Fix, FixZ in a 3D sketch: the point's z (saved as skconz)
    std::string expr;            // optional expression that drives value
    int axis = 0;                // Symmetric: the line its pairs mirror about. Intersection: the second curve
    std::vector<SkMirrorPair> pairs; // Symmetric: everything mirrored about axis, a and b unused (saved as skconpair)
    bool diameter = false;      // PointLineDistance: value is twice the distance, as a diameter about the line. Radius: value is the diameter (saved as skcondiameter)
    int arcCond = 0;            // Distance whose a or b is a circle or arc (else a point): 0 between centers, 1 nearest rims, 2 farthest rims (saved as skconarc)
    bool radius = false;        // PointLineDistance: the plain distance, shown as a radius about the line, "R" (saved as skconradius)
    std::vector<int> path;      // PathLength: its curves, in the order picked (saved as skconpath)
    bool hidden = false;        // a dimension not drawn: a path whose length is only used in equations (saved as skconhidden)
    bool driven = false;        // a dimension that only reads the size, as SolidWorks' driven (reference) dimensions: the solver
                                // skips it and sets value to what it measures after each solve (saved as skcondriven)
    int annotation = 0;         // also drawn in the 3D view outside the sketch: 0 no, kAnnotShown, kAnnotHidden (listed, not drawn). File line skconannot
    std::string folder;         // the tree folder an annotation is in, empty for none (saved as skannotfolder)
    bool placed = false;        // a dimension moved by hand: its label sits at labelU, labelV, relative to what it measures
    double labelU = 0, labelV = 0;
    // Angle: value (never negative) is the sweep from one of line a's two rays, from where the lines cross, to one of
    // line b's: kAngleNegA and kAngleNegB pick the rays against each line's p0 to p1, and kAngleCw sweeps clockwise.
    // The solver only needs the sense (kAngleCw); the rays say which of the angles there the user placed it on (skconrays).
    int angleRays = 0;
    // How a dimension shows, each -1 to follow the app's Settings (all saved as skdimstyle).
    int showText = -1;     // a kDimText* value
    int showArrows = -1;   // a kDimArrows* value
    int showCentered = -1; // the value at the middle of its line, 0 or 1
    int showOffset = -1;   // the value off its line on a bent leader, 0 or 1
    bool slid = false;     // dragged along its line, out of reach of the middle: it stays there though centered
    double offU = 0, offV = 0; // offset text: from the leader's grip to the value; both 0 is a usual spot
    int showHead = -1;     // a kDimHead* value: the shape at the line's ends (skdimstyle, optional fields)
    int showBend = -1;     // a kDimBend* value: how a leader meets its value
    double attachA = 0, attachB = 0; // a straight dimension's attach points, slid along their extension lines from what they
                                     // measure (sketch units, toward the dimension line); the size is unchanged
    // Tolerance and precision, each -1 to follow the dimension's type and the Options (all saved as skdimtol).
    int tolType = -1;                     // a tolerance (app.cpp kTol*): with one, tolPlus and tolMinus are its own
    double tolPlus = 0.1, tolMinus = 0.1; // the upper deviation, and the lower one as a positive amount
    int decimals = -1;                    // the value's decimals, 0 to 6
    int tolDecimals = -1;                 // the tolerance's, 0 to 6, or 7 for as many as the value's
    int removeInner = -1;                 // no line between the extension lines when the arrows are outside, 0 or 1
    // Text around the value, as SolidWorks' Dimension Text: lines with "<DIM>" where the value goes (empty: the value
    // alone; without <DIM>, no value), their alignment (0 left, 1 centered, 2 right) and all in capitals (saved as skdimtext).
    std::string textAbove;
    int textAlign = 1;
    bool upperCase = false;
    // A dimension's own name, as equations write it after the sketch's ("Sketch1.Width"); empty: D and its place in the
    // sketch (sketchItemName). Expressions keep the id, so renaming changes nothing that uses it (saved as skdimname).
    std::string name;
    bool operator==(const SkConstraint&) const = default;
};
// Arrow heads, the "head modules" of the design sheet: each sits on the end of a line that reaches its target.
enum { kDimHeadFilled = 0, kDimHeadOpen, kDimHeadHollow, kDimHeadHalf, kDimHeadDot, kDimHeadCircle, kDimHeadTick, kDimHeadReverse, kDimHeadNone, kDimHeadCount };
// A leader into its value: straight to it (Simple), bending into a landing under it (Underlined), or into a short
// landing beside it (Tail). A radius can also have its value turned along the leader, at its end (Angled).
enum { kDimBendSimple = 0, kDimBendUnderlined = 1, kDimBendTail = 2, kDimBendAngled = 3 };
// The value above its line and along it; breaking the line, level; or breaking it, along it.
enum { kDimTextAbove = 0, kDimTextLevel = 1, kDimTextAlong = 2 };
// Arrows: by the room there is, pointing in from outside, or out from inside.
enum { kDimArrowsAuto = 0, kDimArrowsOutside = 1, kDimArrowsInside = 2 };
enum { kAngleNegA = 1, kAngleNegB = 2, kAngleCw = 4 };
// A piece of the model projected onto the sketch, as fixed geometry the solver can use like any other.
// `key` is the edge's edgeKey, which survives edits. Which edge or end, when several share that key,
// is whichever is nearest to where the reference already is.
inline const char* const kOriginKey = "origin"; // an SkRef key meaning world 0,0,0 rather than an edge
inline const char* const kOnEdgePrefix = "on|"; // a point key: this, then an edge's key, for a spot along it rather than an end
inline const char* const kSketchCurvePrefix = "sketch|"; // a PlaneRef key: this, the sketch's id, "|", and a curve's id
inline const char* const kSketchPlanePrefix = "sketchplane|"; // a PlaneRef Plane key: this, then a sketch's id, for the plane it's drawn on
inline const char* const kPlanePrefix = "plane:"; // Sketch.face: this, then the id of the plane feature it sits on
inline const char* const kOutlinePrefix = "outline|"; // an SkRef key: this, then the root of a curved face whose outline it follows
inline const char* const kRefPlanePrefix = "refplane|"; // an SkRef key: this, then "0".."2" for a base plane or a plane feature's id; the line where it cuts the sketch
inline const char* const kRefAxisPrefix = "refaxis|"; // an SkRef key: this, then "0".."2" for X, Y, Z or an axis feature's id
inline const char* const kSketchPointPrefix = "skpoint|"; // an SkRef key: this, another sketch's id, "|", and its point's id
inline const char* const kRoundAxisPrefix = "round|"; // a PlaneRef::Axis key: this, then the root of a cylinder, cone or torus face, for its own axis (a temporary axis)
struct SkRef {
    std::string key;
    int point = 0;  // an end of the edge: this fixed point
    int entity = 0; // or the whole edge: this construction line or circle
    // Seen along the sketch's normal, two of what the key means can fall on one spot, such as both ends of an upright edge.
    // Which one it was, counted up the normal; -1 when there's only one, or in files older than this.
    int level = -1;
};
// A regular polygon around a construction circle. It stays one object so its side count can be changed, by a variable
// too: the lines it keeps keep their ids, so faces made from them keep their names. Deleting or trimming a piece makes it plain lines.
struct SkPolygon {
    int id = 0, center = 0, circle = 0;
    std::vector<int> points, lines; // lines[i] joins points[i] to the next one
    double sides = 6;
    std::string sidesExpr;
};
// Curves kept at a distance from others, and following them. The distance is always shown positive: the side is a choice,
// and a negative value only means the other side. Deleting or trimming a piece, or one of its Offset relations, makes it
// plain curves. The distance is a normal dimension (dim): a Distance to line from the first curve's start to its source
// line, or a Distance between nearest rims for an arc or circle, so it shows, edits, takes variables and deletes as every
// dimension does. Deleted (or driven), the distance is a solver unknown of its own: the curves stay offset, at any distance.
struct SkOffset {
    int id = 0;
    std::vector<int> sources, curves, curves2; // curves2: the other side, when going both ways
    double value = 1;
    std::string expr; // only in files from before dim: moved onto the dimension
    int dim = 0;      // its dimension's id; 0 in old files, which get one. Saved
    bool flip = false, both = false;
    bool negative = false; // the expression came out negative, which swaps the side
    double builtValue = -1; bool builtFlip = false, builtBoth = false; // what the curves are now. Not saved
    std::string problem; // why the last change couldn't be made. Not saved
};
// Sketch text, as SolidWorks: a string whose letters' outlines are closed loops of lines and Beziers, laid along a guide
// curve, or along a straight line from a point when there's none. It stays one object, rebuilt from its settings whenever
// the guide or a value moves: its points are its own and the solver never sees them. Deleting or trimming a letter's
// curve makes it plain curves. Font: a .ttf/.otf file name, looked for beside the app, then in Windows' fonts.
struct SkText {
    int id = 0;
    std::string text = "Text", font = "arial.ttf";
    int curve = 0;  // the guide curve, or 0: a straight line from anchor at `angle` degrees
    int anchor = 0; // a sketch point, where text with no guide starts. 0: the sketch's origin
    double height = 5, spacing = 1, at = 0, angle = 0; // capital height; advance factor (1: the font's own); along the guide
    std::string heightExpr, spacingExpr, atExpr, angleExpr;
    int align = 0;                    // 0 from the start (at: how far in), 1 centered (at: shift), 2 to the end (at: how far back)
    bool below = false;               // hangs under the guide, its tops on it, instead of standing on it
    bool reverse = false;             // reads the guide from its end, which also swaps the side it's on
    std::vector<int> points, curves;  // what it made, in order
    std::string builtShape;           // which letters the curves are now. Not saved
    std::string problem;              // why the last change couldn't be made. Not saved
};
// A linear or circular sketch pattern, as SolidWorks: copies of `sources` laid out from its settings. Like text, the
// copies are rebuilt after every solve and the solver never sees them, so they follow their sources wherever those go;
// copies kept across a count change keep their ids, so faces made from them keep their names. Deleting or trimming a
// copy makes them all plain curves; a source deleted drops out of the pattern.
// Kinds beyond linear and circular (see Design.md, "More patterns"): along a curve (dir: a curve, the chain joined to it
// followed; spacing or equal over its length; align turns them with it); to points (targets: the points, ref: the point
// the sources go by, 0 their middle); filling an area (targets: its boundary curves; spacing, stagger, margin, layout,
// angle the rows' direction); variable (columns: dimensions, a row of values per copy, each copy the sources solved
// with them); table (rows of dx, dy, angle about the sources' middle).
enum SkPatternKind { kSkLinear, kSkCircular, kSkCurve, kSkPoints, kSkFill, kSkVariable, kSkTable }; // saved as numbers
enum SkPatternStep { kStepSpacing, kStepEven, kStepPercent, kStepTotal }; // saved as numbers
struct SkPattern {
    int id = 0;
    bool circular = false;     // kept as kind == kSkCircular, for older code and files
    int kind = kSkLinear;
    std::vector<int> sources;  // curves and lone points
    int dir = 0;               // linear: the line it runs along (0: at `angle` degrees from the sketch's x). Circular: the center point. Curve: the curve
    double count = 3;          // how many, the sources included
    double spacing = 10;       // linear: between two copies
    double angle = 0;          // linear without a line: its direction. Circular: the whole sweep when `equal`, else between two copies
    std::string countExpr, spacingExpr, angleExpr;
    bool flip = false;         // the other way along the line, or clockwise
    bool two = false;          // linear: a second direction too, so the copies make a grid
    int dir2 = 0;              // the second direction's own line, count, spacing, angle and flip
    double count2 = 3, spacing2 = 10, angle2 = 90;
    std::string count2Expr, spacing2Expr, angle2Expr;
    bool flip2 = false;
    // Instances to skip, as keys: which copy it is, counting from 1; in a linear pattern, its place along the first
    // direction plus 1000 times its place along the second. `keys` are its copies' own, in order, so a changed count or
    // skip keeps every other copy's ids. Not saved.
    std::vector<int> skip, keys;
    // Dimensions deleted on the drawing, a bit each: 1 << 0 count, 1 spacing, 2 angle, 3 to 5 the second direction's.
    // A deleted count only hides. A deleted spacing or angle frees it: the copies stay, and the solver may change it, so
    // relations and dimensions on the copies place them.
    int off = 0;
    std::map<int, std::pair<double, double>> labels; // how far each of those was dragged from its place, in the sketch
    bool equal = true;         // circular: copies spread over `angle` (all the way round at 360). Curve: over its whole length
    bool align = false;        // curve: copies turn with it
    std::vector<int> targets;  // points: where copies go. Fill: the boundary's curves
    int ref = 0;               // points: the point the sources go by; 0 their middle
    double stagger = 60, margin = 0; // fill: rows' angle to each other (90 square, 60 staggered), and room kept from the boundary
    int layout = 0;            // fill: 0 rows, 1 rings around the sources
    // What `spacing` (and `spacing2`) says, an SkPatternStep: between two copies; nothing, the copies spread evenly to the end of
    // the direction's line; a percentage of that line's or the followed path's length; or from the first copy to the last.
    // A curve pattern spread evenly is `equal`, as before.
    int step = 0, step2 = 0;
    int axis = 0, axis2 = 1;   // in a 3D sketch without a line: along (or around, for circular) its X, Y or Z
    bool fromSource = false;   // curve: sources lying on the curve run on from where they are. Off in files from before it
    std::string staggerExpr, marginExpr;
    std::vector<int> columns;  // variable: the dimensions (constraint ids) each copy sets
    std::vector<std::vector<TableCell>> rows; // variable: a cell per column; table: dx, dy, angle. One row per copy
    std::vector<int> points, curves; // the copies, one after another, each in the order of its sources' points and curves
    std::string problem;       // why the last change couldn't be made. Not saved
};
// A picture laid in a sketch, as SolidWorks' Sketch Picture: a PNG or JPG drawn on the sketch's plane, to trace over.
// It isn't geometry: the solver and the features never see it. A picture "on a plane" is one in a sketch on that plane.
struct SkPicture {
    int id = 0;
    std::string file;                  // where the image is; it's read from there each time the part opens
    double x = 0, y = 0;               // its center, in the sketch
    double width = 100, height = 100;  // in the sketch's units
    double angle = 0;                  // degrees, around its center
    bool lockAspect = true;            // width and height move together, keeping the image's own shape
    double transparency = 0;           // percent: 0 opaque, 100 invisible
};
// A formula written on a sketch, drawn as on paper (formula.cpp, mathtext). It shows one of the part's variables, so what
// it says is worked out, saved and used like any variable. Without one, it only shows what expr comes to.
struct SkFormula {
    int id = 0;
    std::string var;        // the variable it shows
    std::string expr;       // or its own expression, when var is empty
    double x = 0, y = 0;    // its top left, in the sketch
    double size = 20;       // its letters' height in pixels: like a dimension's, the same at any zoom
    int show = 0;           // 0 the formula and its result, 1 the formula, 2 the result
};
struct Sketch {
    std::string id;   // permanent and hidden: references use it. People see sketchName().
    std::string name; // set by renaming; empty means the automatic name
    bool hidden = false; // not shown in grey outside of editing it
    bool space = false; // a 3D sketch: no plane, its points' x, y, z are the part's own (plane 0, offset 0). File line skspace
    int plane = 0; // 0 XY, 1 XZ, 2 YZ, 3 on a part's flat face
    std::string face; // plane 3: the face's root name, so the sketch follows it through edits
    double origin[3] = {0, 0, 0}, xdir[3] = {1, 0, 0}, ydir[3] = {0, 1, 0}; // plane 3: its frame, before scale
    double offset = 0;
    std::string offsetExpr;
    int nextId = 1;
    std::vector<SkPoint> points;
    std::vector<SkEntity> entities;
    std::vector<SkConstraint> constraints;
    std::vector<SkRef> refs;
    std::vector<SkPolygon> polygons;
    std::vector<SkOffset> offsets;
    std::vector<SkText> texts;
    std::vector<SkPattern> patterns;
    std::vector<SkPicture> pictures;
    std::vector<SkFormula> formulas;
    // Where it stands in the tree while no feature is built from it: after this feature, kSketchAtTop before them all,
    // or empty when not known (files from before it): then after the last feature it sits on or refers to.
    std::string after;
    std::string folder; // the tree folder it's in while unused; empty: none
    std::map<int, std::string> pointNames; // names given to its own points, by id (file line skpointname)
};
inline const char* const kSketchAtTop = "^";

// What a plane feature is defined from: up to three, each with its relation to the plane (rel). Left on Auto: two points,
// through the first, square to the line between them; a line or curve and a point, square to it there; a face or plane,
// offset from it, or parallel through a point; two, midway between them; a curved face, tangent to it.
// Where two planes fit, Feature.otherSide picks the other one.
// Axis features, revolves and circular patterns use them too, for a line to turn around.
struct PlaneRef {
    enum Type { Point, Edge, Face, Plane, Axis } type = Point;
    std::string key;            // Point, Edge: edgeKey or kOriginKey. Face: root. Plane: "0", "1", "2" for XY, XZ, YZ, or a plane feature's id.
                                // Axis: "0", "1", "2" for the X, Y and Z axes, or an axis feature's id.
    double hint[3] = {0, 0, 0}; // before scale: which corner or edge, when several share the key
    // A plane feature's own: how the plane stands to this reference (file line planerel). Auto: the likeliest for what's
    // picked (computePlane). Project: the point where it lands on the curved face. Screen: through the point, facing `view`.
    enum Rel { Auto, Coincident, Parallel, Perpendicular, Tangent, Angle, Offset, Mid, Project, Screen };
    int rel = Auto;
    double view[3] = {0, 0, 1};
};
// A plane feature's result, before scale.
struct RefPlane { std::string id; double origin[3], x[3], y[3]; bool tangent = false; int rels[3] = {0, 0, 0}; }; // tangent: it has another side (otherSide); rels: what each reference's relation came out as
// An axis feature's result, before scale: a point on it and its direction, of length 1.
struct RefAxis { std::string id; double origin[3], dir[3]; };
// A point feature, before scale. Referenced anywhere a corner is, by kRefPointPrefix and its id.
struct RefPoint { std::string id; double at[3]; };
inline const char* const kRefPointPrefix = "refpoint|";
// The point features the calling thread's references are looked up in; returns the ones before. A rebuild sets its own as
// it goes and puts the old ones back. The app gives its last build's.
const std::vector<RefPoint>* useRefPoints(const std::vector<RefPoint>* points);
// Points called by name (see Design.md). A point key of kNamedPointPrefix and a name means whichever point has that name
// and is there at that step: a sketch's point (Sketch::pointNames) or a point feature with a name of its own. None, or
// several, and it isn't found: never guessed.
inline const char* const kNamedPointPrefix = "named|";
struct NamedPoint { std::string name, owner; int item = 0; double at[3] = {0, 0, 0}; }; // owner: the sketch or point feature; item: the sketch point's id; at: before scale
const std::vector<NamedPoint>* useNamedPoints(const std::vector<NamedPoint>* points); // as useRefPoints
// Where a by-name key is, among the thread's named points, leaving out those of sketch `skip`. False, with why, when it's none or several.
bool namedPointAt(const std::string& key, const std::string& skip, double at[3], std::string* why = nullptr);

// What the measurements came to, by feature id, before scale (an angle in degrees), and why the others have none.
struct Measured { std::map<std::string, double> values; std::map<std::string, std::string> missing; };
// The measurements the calling thread's formulas read; returns the ones before. As useRefPoints: a rebuild sets its own.
const Measured* useMeasured(const Measured* measured);

struct Feature {
    std::string id;          // permanent and hidden, e.g. "extrude1". People see featureName().
    std::string name;         // set by renaming; empty means the automatic name
    std::string material;     // the material slot its faces get in the export, by name. Empty: "Default"
    std::string folder;       // the feature tree folder it's in, by TreeFolder id; empty: none
    Kind kind = Kind::Extrude;
    Op op = Op::Union;
    double x = 0, y = 0, z = 0; // patterns and mirrors: an offset or a point, by kind
    double a = 1, b = 1, c = 1; // by kind: Extrude's depth is c, Revolve's angle a, a pattern's count and spacing a and b
    double tiltDeg = 0;         // tilt of the axis about world X
    int sides = 24;             // segments per 360 degrees of this shape's curved faces
    bool sidesExplicit = false; // explicit settings win over inherited ones on shared circles
    double seamDeg = 0;         // main lengthwise seam, in the shape's own frame
    std::vector<double> extraSeamsDeg; // additional drawn lengthwise seams
    double radius = 0.1;        // Fillet radius or chamfer distance
    double segments = 0;        // Fillet and Chamfer: strips across it; 0 leaves it automatic
    // Fillet and Chamfer types, as SolidWorks has them (see Design.md, "Fillet and chamfer types").
    // Fillet blendType: 0 constant size, 1 variable size, 2 face fillet, 3 full round.
    // Chamfer blendType: 0 equal distance, 1 distance-distance, 2 angle-distance, 3 offset face. Corners stay in planeRefs.
    int blendType = 0;
    int profile = 0;            // Fillet cross-section: 0 circular, 1 conic rho, 2 conic radius, 3 curvature continuous
    bool asymmetric = false;    // Fillet: radius2 on the second face
    double radius2 = 0.1;       // asymmetric fillet's or chamfer's second distance; a variable fillet's end radius; corner chamfer's 2nd
    double radius3 = 0.1;       // corner chamfer's third distance
    double chamferAngle = 45;   // angle-distance chamfer
    static constexpr double kLeastRho = 0.01, kMostRho = 0.99; // at 0 it is a flat cut, at 1 the sharp corner itself
    double rho = 0.5;           // conic rho, between those; conic radius profile: the shoulder radius is in conicRadius
    double conicRadius = 0.1;
    bool flipSide = false;      // the first distance on the other face
    bool tangentPropagation = true;
    bool straightTransition = false; // variable fillet: straight between the given radii instead of smooth
    bool narrowEnds = false;    // on a surface, where an end would stop square inside a wall: it narrows to the edge's own end instead. File line narrowends. A size that varies ignores it
    double partialStart = 0, partialEnd = 0; // percent of each chain left unblended at its start and end (partial edge)
    struct BlendPoint { double t = 50, r = 0.1; }; // t: percent along the chain
    std::vector<BlendPoint> varPoints; // variable fillet: radii along each chain, between radius (start) and radius2 (end)
    std::vector<std::string> faceSet1, faceSet2, faceSetCenter; // face fillet (1, 2) and full round (1, center, 2), by root
    std::vector<EdgeRef> edges; // Fillet and Chamfer
    std::string sketch;         // Extrude and Revolve: the profile's sketch
    int axis = 0;               // Revolve: id of the sketch line to turn around, unless planeRefs holds an axis
    std::vector<PlaneRef> planeRefs; // Plane, with its offset along the normal in c. Chamfer: the corners it cuts. Extrude: what it goes up to.
                                     // Axis: what defines it. Revolve: planeRefs[0], when there, is the axis instead of a sketch line.
    std::vector<std::string> cutBodies; // A cut, or a solid merged with the part: only bodies holding faces of these features. Empty: every body it reaches.
    std::vector<std::string> regions;   // Extrude, Revolve, Sweep: the sketch's areas it uses, by SkRegion key. Empty: automatic (holes inside)
    std::string path;           // Sweep: the sketch it follows; its profile is sketch
    std::vector<std::string> loftGuides; // Loft: its guide curves, each a sketch, a projected curve or a model edge (edgeCurveId). File line loftguide
    // Loft, the rest of SolidWorks' settings (LoftOptions in guide.h says what each does). loftEnds: its start constraint and
    // its end constraint; loftGuideEnds: how it leaves each guide, by loftGuides' order, missing for none; loftEnd takes
    // either, the guides from 2. `type` is a LoftOptions constraint, angle in degrees, dir the direction picked, lengths the
    // profile's own points with a tangent length of their own (Apply to all off). loftCenter: the centerline's id.
    // loftStarts: by profile, the point the loft runs from. Its thin wall is thin, thickness, thickness2 and thinSide. File
    // lines loftend, loftendlength, loftstart, loftopts, loftcenter.
    struct LoftEnd { int type = 0; double length = 1, angle = 0; bool flip = false; std::vector<PlaneRef> dir; std::map<int, double> lengths; } loftEnds[2];
    std::vector<LoftEnd> loftGuideEnds;
    LoftEnd& loftEnd(int i) { if (i < 2) return loftEnds[i]; if ((int)loftGuideEnds.size() < i - 1) loftGuideEnds.resize(i - 1); return loftGuideEnds[i - 2]; }
    std::map<std::string, int> loftStarts;
    // Connectors, each by profile: a curve of it and how far along (0 to 1). They say which places the loft joins, instead of
    // loftStarts. File line loftconnector: which one, the profile, the curve, how far.
    std::vector<std::map<std::string, std::pair<int, double>>> loftConnectors;
    std::string loftCenter;
    int loftInfluence = 0, loftSections = 0;
    bool loftClosed = false, loftMerge = false, loftMicro = false;
    std::vector<std::string> sections; // Loft: the sketches it passes through, in order. Sweep: its guide curves, each a sketch or a projected curve
    std::vector<std::string> draftFaces;     // Draft: the faces it tilts, by root. planeRefs[0] is its neutral plane, a its angle in degrees,
                                             // and the pull direction is the plane's normal, reversed by flipNormal
    std::vector<std::string> patternTargets; // Mirror and patterns: the features repeated; empty means the whole part so far.
    std::vector<std::string> patternBodies;  // Or instead, whole bodies, solid or surface, each by the root of a face on it (file line patternbody).
    std::vector<std::string> patternFaces;   // And single faces, by root (file line patternface): of a solid, merging, the boss or hole they
                                             // make (facesToRepeat in model.cpp); otherwise surfaces of their own.
    // Boolean between bodies, each body by the root of a face on it: the main bodies and the tool bodies (file lines
    // booltarget, booltool), what it does (boolOp: kBoolCombine...), and whether Subtract and Intersect keep the tools.
    enum { kBoolCombine, kBoolSubtract, kBoolIntersect, kBoolExclude };
    std::vector<std::string> boolTargets, boolTools;
    int boolOp = kBoolCombine;
    bool keepTools = false;
    // Delete Body: the bodies, each by the root of a face on it. Delete Face: the faces, by root, and how (deleteMode):
    // kDeleteOpen leaves the body open, a surface body; kDeletePatch grows the faces around to close it again.
    // File lines deleteroot, deletemode.
    enum { kDeleteOpen, kDeletePatch };
    std::vector<std::string> deleteRoots;
    int deleteMode = kDeleteOpen;
    // Split Line: its sketch's curves (Feature.sketch) go out along the sketch's normal and cut the faces they cross into
    // pieces, each with a name of its own. splitWay: kSplitForward along the normal, kSplitBackward, kSplitBoth. The
    // bodies it splits, each by the root of a face on it: splitTargets, empty for every solid. File lines splitway,
    // splittarget. splitFaces: the face roots it may cut, as SolidWorks' Faces to split; empty, every face it crosses.
    // File line splitface. splitType: kSplitProjection (the sketch) or kSplitIntersection (splitTools, a face root per
    // surface or solid body cutting through; file lines splittype, splittool).
    enum { kSplitForward, kSplitBackward, kSplitBoth };
    enum { kSplitProjection, kSplitIntersection };
    int splitWay = kSplitBoth;
    int splitType = kSplitProjection;
    std::vector<std::string> splitTargets;
    std::vector<std::string> splitFaces;
    std::vector<std::string> splitTools;
    // Project Curve, as SolidWorks: a 3D curve, no geometry of the part. With projectOnto empty, Feature.sketch's curves
    // go out along its normal (splitWay, as Split Line) onto projectFaces (face roots; empty: every face they reach).
    // With projectOnto set (a second sketch), each sketch goes out along its own normal both ways, and the curve is
    // where the two meet. Its result is Build::curves, which a Sweep takes as its path (Feature.path = its id).
    // File lines projectonto, projectface; splitway as Split Line.
    std::string projectOnto;
    std::vector<std::string> projectFaces;
    // Planar Surface: a flat surface body filling Feature.sketch's closed areas, or with no sketch, closed loops of the
    // edges in planeRefs, all on one plane (buildPlanarSurface). Faces <id>/face<n>.
    // Fill Surface: a surface inside the closed loop of edges in planeRefs. Blend Surface: one from the edges in planeRefs to
    // those in planeRefs2 (buildPatchSurface, patch.h). contact: how it leaves the faces beside: 0 touching, 1 tangent, 2 with
    // their curvature, 3 with its rate of change too (blend only); contact2 for the second side. pull: how far a blend keeps
    // each side's direction. patchEdges, by edge key: an edge's own contact (-1: the feature's), and `other`, the other of its
    // two faces. flipNormal: the sides joined the other way round. Faces <id>/face<n>. File lines patch, patchedge.
    struct PatchEdge { int contact = -1; bool other = false; };
    int contact = 1, contact2 = 1;
    double pull1 = 1, pull2 = 1;
    std::map<std::string, PatchEdge> patchEdges;
    // Shell, as SolidWorks: the solids holding shellFaces are hollowed to `thickness`, those faces left open. Inward,
    // or outward with shellOutward. No faces: the solid is hollowed closed. File lines shellface, shellopts.
    std::vector<std::string> shellFaces;
    bool shellOutward = false;
    // Suppressed: skipped by the rebuild, as if it weren't there, but kept with its settings (file line suppressed).
    bool suppressed = false;
    // Left out of the game mesh, which is built without it, its shape baked into the textures on an FBX export (detail.h;
    // file line bakeonly). The CAD part keeps it.
    bool bakeOnly = false;
    // Assemblies (a Part with `assembly` set, saved as .sasm). Component: the part file `file` (relative to the assembly's
    // folder, or absolute) placed by a move of x, y, z (part units) then turns a, b, c (degrees, about X, then Y, then Z),
    // its faces named "<component id>/<the part's root>". `fixed`: mates never move it. Mate: mateFaces are two faces
    // of components, by root; mateType says how they're held, c is the distance or angle, flipNormal the aligned way.
    // Mates move the components they reach from where their placement puts them. File lines compfile, mateface, mate.
    std::string file;
    bool fixed = false;
    enum MateType { kMateCoincident, kMateParallel, kMatePerpendicular, kMateDistance, kMateAngle, kMateConcentric }; // saved as numbers: add at the end
    int mateType = kMateCoincident;
    std::vector<std::string> mateFaces;
    // Mirror: planeRefs[0] is the plane. Patterns: planeRefs[0] is the direction or axis, or with none, axis is 0 X, 1 Y, 2 Z. Count is a. Spacing or total angle is b.
    // EndReference is Up to vertex: a point. EndUpToSurface: planeRefs are faces (flat or curved) or planes, and the end
    // follows their shape. EndUpToBody: planeRefs[0] is a face of the body, and the end is where it first meets that body.
    enum End { EndDistance, EndThrough, EndThroughBoth, EndReference, EndMidPlane, EndUpToNext, EndUpToSurface, EndUpToBody }; // saved as numbers, so only add at the end
    // Up to vertex, surface or body: what it goes up to is moved this far along the extrude's way, past it when positive,
    // short of it when negative. Its own field, so it works the same whatever was picked.
    double endOffset = 0;
    bool flipNormal = false;    // Plane: its normal the other way, so sketches on it face the other side
    bool otherSide = false;     // Plane tangent to a cylinder: the other of its two tangent places
    // Plane: the sideways axis and normal it last settled on, for when its references leave that axis open. It then only
    // turns as far as its normal does (computePlane), so sketches on it never jump. File line planeframe; the build writes it back.
    bool framed = false;
    double frameX[3] = {1, 0, 0}, frameN[3] = {0, 0, 1};
    bool thin = false;          // Extrude: a wall of this thickness along the sketch's curves, which can be open, instead of the area they close
    double thickness = 1;
    int thinSide = 0;           // 0 one side of the curves, 1 the other, 2 half each way, 3 thickness one way and thickness2 the other
    double thickness2 = 1;
    // What a thin wall makes, any mix: the wall as a solid, the sketch's own curves as a surface, and the wall's two sides as
    // surfaces (one that lies on the curves has only its far side: either bit). Without kThinWall, `surface` is set, so
    // everything reads the feature as the surface it is. File line thinmake, left out for the wall alone.
    enum ThinMake { kThinWall = 1, kThinOriginal = 2, kThinSide1 = 4, kThinSide2 = 8 };
    int thinMake = kThinWall;
    int thinCorner = 0;         // outside a sharp corner: 0 the walls carry on until they meet, 1 a straight cut, 2 rounded
    // Extrude: its walls drafted as the Draft feature does (tiltFaces), about where it starts. Degrees; positive narrows
    // the way it goes, negative widens.
    bool draftOn = false;
    double draftAngle = 5;
    int endType = EndDistance;  // Extrude. Up to vertex, surface or body: c is worked out by the build, endOffset is the offset
    // Extrude: where it starts, as SolidWorks' From. StartOffset: from startRefs[0] (a point, a line or axis, a plane or a
    // face, flat or curved), or from the sketch plane with none, moved by fromDistance along the sketch's normal. A
    // point, a line, or a plane or flat face parallel to the sketch gives a flat start at its level; any other face or
    // plane is the start itself, and the end that surface moved by the depth (with a Blind end).
    enum Start { StartSketch, StartOffset }; // saved as numbers, so only add at the end
    int startType = StartSketch;
    std::vector<PlaneRef> startRefs;
    double fromDistance = 0;
    double startOffset = 0;     // Extrude: worked out by extrudeEnd for each build, never saved
    // Extrude: a second side, going the other way from the same start, with its own end (End), depth, references, offset
    // and draft. Ignored with Mid plane and Through all both ways, which already go both ways. File lines side2, side2ref.
    bool side2 = false, draft2On = false;
    int end2Type = EndDistance;
    double c2 = 1, endOffset2 = 0, draftAngle2 = 5;
    std::vector<PlaneRef> planeRefs2;
    // Extrude up to next, a vertex, faces or a body: the same on the other side, as if what it goes up to were mirrored across
    // its start (endMirrors). Takes the place of the second side. Saved on the endoffset line. endMirrored marks that other
    // side while it builds, never saved.
    bool mirrorEnd = false, endMirrored = false;
    // Extrude: along this line, axis, plane's normal or pair of points instead of square to its sketch, depths measured
    // along it. File line dirref. `along` is worked out for each build (a unit vector on the sketch normal's side), never saved.
    std::vector<PlaneRef> dirRefs;
    double along[3] = {0, 0, 0};
    // An Intersect with no chosen bodies: true leaves the bodies it doesn't touch as they are, false removes them.
    bool scopeTouched = false;
    // Surfaces, as SolidWorks' surface tools. With `surface`, an Extrude, Revolve, Sweep or Loft sweeps the sketch's curves
    // (open or closed) into a surface body: open faces with no volume, kept apart from the solids. Its faces are named
    // as the solid's walls are (<id>/side/e<curve id>). A surface extrude is Blind or Mid plane.
    bool surface = false;
    bool capEnds = false;       // surface Extrude: closes each closed profile with flat faces at both ends (<id>/start, <id>/end)
    // Thicken, Knit, OffsetSurface: the faces they take, by root. Thicken and Knit take the whole surface body a face
    // belongs to and use it up, as SolidWorks does; Knit and OffsetSurface also take single faces of solids, as copies.
    std::vector<std::string> surfaceFaces;
    // Thicken: thickness, and thinSide 0 along the surface's normal, 1 against it, 2 half each way. op Union merges the
    // solid with what it touches, NewBody keeps it apart. makeSolid: a closed surface body is filled instead.
    // Knit: tolerance is the widest gap it closes (part units); mergeFaces joins faces on one surface; makeSolid turns a
    // closed result into a solid (op as for Thicken). OffsetSurface: c is the distance (0 copies), flipNormal the other side.
    bool makeSolid = false;
    bool mergeFaces = true;
    // The surfaces it takes stay as bodies of their own, and what it makes is named <id>/<face>; off, they're used up.
    // Knit, Thicken, and Split Line (the surface bodies it cuts; file line splitopts).
    bool keepSurfaces = false;
    bool splitUseTools = false; // Split Line, Intersection: the bodies that cut are used up, once they cut something (splitopts)
    double tolerance = 0.0025;
    // More patterns (see Design.md, "More patterns"). Curve: along f.path's sketch, or planeRefs[0] (an edge or sketch
    // curve); count a, spacing b, or spread over its length with patternEqual; patternAlign turns copies with it;
    // flipNormal runs from its other end. Point driven (SketchPattern, its name when it only took a sketch): a copy at
    // each point of f.sketch (constructionPoints) and at each point of refs2 (a point feature: all it makes), moved
    // from planeRefs[0] (a point) or the middle of what's repeated. Fill: inside f.sketch's curves or planeRefs[0] (a
    // flat face); spacing b, rows at fillStagger degrees (fillLayout 0) or rings (1), fillMargin from the edge, tiltDeg
    // the rows' direction. Variable: each row of `table` sets the fields in tableColumns ("extrude1.depth",
    // "sketch1.d3", a variable) and builds the targets again. Table: rows of dx, dy, dz, angle in planeRefs[0]'s frame
    // (the world's without one), turning about the normal through the middle of what's repeated.
    bool patternEqual = false, patternAlign = false;
    // Point driven, by a sketch: its lone points, centers and curves' ends, construction geometry's only with 1. 2, a file
    // from before the choice: lone points and circle centers alone, construction circles' too. File line patternpoints.
    int constructionPoints = 0;
    // Linear: a second direction (patternTwo), as the first is set: refs2 or the main axis axis2, count2, spacing2, flip2.
    // Linear and circular: flipNormal goes the other way. Circular: patternEach, b is the angle from one copy to the next.
    // patternSkip: copies left out, by number: from 1, a linear one's place along the second direction adding 1000 each.
    // A copy's number is in its faces' names, so a changed count or skip leaves every other copy's names alone.
    bool patternTwo = false, flip2 = false, patternEach = false;
    double count2 = 3, spacing2 = 1;
    int axis2 = 1;
    std::vector<PlaneRef> refs2;
    std::vector<int> patternSkip;
    // Linear, curve, and a point along a curve: what the spacing says, an SkPatternStep, as in a sketch pattern (spread2:
    // the second direction's). A curve pattern spread evenly is patternEqual. File line spread.
    int spread = 0, spread2 = 0;
    // Point, with alongCurve: a points along planeRefs' curves or f.path's sketch, as SolidWorks' reference points: the first
    // at fromDistance from the curve's start (flipNormal: from its other end), the others by spread and b. Even ones leave
    // the curve's ends out without withEnds. With kStepPercent fromDistance is a percentage too. The first is called f.id, the others
    // f.id/2, f.id/3... File line pointalong.
    bool alongCurve = false, withEnds = true;
    // Measure: what it takes from planeRefs, for formulas to use (see Design.md, "Measurements").
    enum MeasureWhat { MeasureLength, MeasureDistance, MeasureAngle, MeasureArea, MeasureVolume }; // saved as numbers, so only add at the end
    int measure = MeasureLength;
    int fillLayout = 0;
    double fillStagger = 60, fillMargin = 0;
    std::vector<std::string> tableColumns;
    std::vector<std::vector<TableCell>> table;
    // Insert Part: `file` (as a component's) comes in at its own origin, op NewBody, Union or Cut, its faces named
    // "<id>/<root>". Move/Copy Body: the bodies in patternBodies, or holding faces of the features in patternTargets,
    // move by x, y, z (plus from planeRefs[0] to planeRefs[1], two points) and turn a, b, c degrees about X, Y, Z, then
    // scale by moveScale, about movePivot (0 the origin, 1 the bodies' middle). moveCopy keeps them and adds
    // moveCount copies, each moved again from the last, named "<id>/<n>/<root>".
    double moveScale = 1, moveCount = 1;
    bool moveCopy = false;
    int movePivot = 1;
    std::map<std::string, std::string> exprs; // field key -> expression that drives it
    // Field key -> how its value shows as a 3D annotation: a dimension's look, placement and folder, with its state in
    // .annotation (kAnnotNone: kept only for its look, not saved). File line annotation, then the sketch dimensions' look lines.
    std::map<std::string, SkConstraint> annotations;
};

// A material's shader nodes (the Shading tab), as Blender's: nodes joined output to input, ending in a Material Output.
// The types and their sockets are in shading.h. See Design.md, "Shading nodes".
struct ShaderNode {
    int id = 0;
    std::string type;                                   // "principled", "noise", "math"... (shaderNodeDefs)
    float x = 0, y = 0;                                 // its top left on the canvas
    int option = 0;                                     // its choice: Math's operation, Mix's blend, Texture Coordinate's...
    std::map<std::string, std::array<float, 3>> values; // an input's own value, while nothing is linked to it
    std::map<std::string, std::string> exprs;           // a number input's value from an expression of the part's variables
    std::vector<std::array<float, 4>> stops;            // Color Ramp: position, then color
    std::string file;                                   // Image Texture: the image's path
    std::string name;                                   // the user's own name for it, empty for its type's (shaderNodeName)
};
struct ShaderLink {
    int from = 0, to = 0;
    std::string fromSocket, toSocket;
    int place = 0; // its pin's place on its output's hub, from 1, once the user ordered them; 0: by where it goes. Looks only
};
// A titled box behind some nodes, saying what that part of the graph does. Only where it is says which nodes are in it.
struct ShaderFrame {
    int id = 0; // from nextId, as nodes'
    std::string title, text;
    float x = 0, y = 0, w = 400, h = 300; // on the canvas
    unsigned color = 0x6D6D6D;            // 0xRRGGBB
};
// Something of a node shown in the Materials tab's Pinned section: one input, or the whole node (input empty).
struct ShaderPin { int node = 0; std::string input; };
struct ShaderGraph {
    std::vector<ShaderNode> nodes;
    std::vector<ShaderLink> links;
    std::vector<ShaderFrame> frames;
    std::vector<ShaderPin> pins; // in the order they were pinned
    int nextId = 1;
    // Ctrl+Shift+click's preview, as Blender's Node Wrangler: this node's output shown alone, flat, in the views. Not
    // saved and not exported: the bake and the FBX always get the material itself.
    int previewNode = 0;
    std::string previewSocket;
    bool empty() const { return nodes.empty(); }
};

// A named surface look, as a metallic-roughness PBR material. A face takes the one set on it, else its feature's,
// else Default. The view shows its color and transparency, and the export gets a slot per material with its values.
struct Material {
    std::string name;
    double color[3] = {0.553, 0.62, 0.671}; // base color, #8D9EAB as the user asked
    double metallic = 0, roughness = 0.5, specular = 1, transparency = 0, ior = 1;
    double grain = 0; // a satin, sandblasted finish's fine grain, 0 to 1: shown in the view only; file column 11, written when set
    // Nodes, when it uses them: the Rendered view evaluates them; the raster view and exports take the Principled
    // node's own values, which the editor copies into the fields above (syncPlainFromGraph).
    ShaderGraph graph;
    int preview = 1; // the shape its preview and its icon in lists show (PreviewShape): 0 a square, 1 a ball, 2 a cube; file line mpreview, written when not a ball
};
inline const double kDefaultMaterialColor[3] = {1, 1, 1}; // see defaultMaterial
const Material& defaultMaterial();
// Copper, steel, aluminium, stainless steel (Inox), glass, frosted glass, rubber and paint, to start a material from.
const std::vector<Material>& materialLibrary();
// One material as a part file writes it (its material line and its nodes), and back; parseMaterial wants a whole file.
std::string serializeMaterial(const Material& m);
bool parseMaterial(const std::string& text, Material& out, std::string* error = nullptr);
// The user's own library: a folder of .xmat files, one material each, a part file holding only that material. Saving
// a name already there replaces it; files that don't read are skipped and named in problems.
bool saveLibraryMaterial(const std::string& folder, const Material& m, bool* replaced = nullptr, std::string* why = nullptr);
std::vector<Material> libraryMaterials(const std::string& folder, std::vector<std::string>* problems = nullptr);

// A feature tree folder, as SolidWorks': it groups a run of features that follow each other in the history, and
// changes nothing in the build. Its features name it in Feature::folder.
// Folders nest: parent is the folder it's in, empty at the top. A folder's features, its subfolders' included, follow
// each other in the history.
struct TreeFolder { std::string id, name, parent; }; // name: empty for the automatic "Folder<n>"
inline std::string folderColorKey(const std::string& id) { return "folder:" + id; } // its color in Part::colors; none: the app's kFolderColor

struct Part {
    std::vector<TreeFolder> folders;
    std::vector<Material> materials;
    // Which of them faces and features without a material of their own get; empty: the built-in one
    // (defaultMaterial), which the app doesn't list. Saved as defaultmaterial.
    std::string defaultMaterial;
    std::map<std::string, std::string> faceMaterials; // a face's root -> the material set on that face, over its feature's
    std::vector<Feature> features;
    int rollback = -1; // only this many features are built, as with SolidWorks' rollback bar. Below 0: all of them
    std::vector<std::string> hiddenPlanes; // planes not drawn: "0", "1", "2" for XY, XZ, YZ, or a plane feature's id
    std::set<std::string> hiddenRoots; // bodies hidden with H, by a face root each: a body with any of these isn't drawn (saved as hiddenroot)
    // Colors the user gave to what's drawn outside a sketch, RGBA as ImGui packs it (R in the low byte). Keys:
    // "sketch:<id>", "curve:<sketch id>:<entity id>", "plane:<key as hiddenPlanes>", "axis:<0-2 or axis feature id>".
    std::map<std::string, unsigned> colors;
    // Color variables: a named color that items follow. colorLinks maps a key as in colors, or "material:<name>" for a
    // material's base color, to the variable it follows. The followers keep a copy of the color (colors, Material::color),
    // which applyColorVars sets again, so everything that reads a color stays as it was.
    struct ColorVar { std::string name; unsigned rgba = 0xFFFFFFFFu; std::string group, comment; };
    std::vector<ColorVar> colorVars;
    // The user's own collections in the Variables window (collection "collection"), sorting global variables and colors:
    // Variable::group and ColorVar::group hold the name of the one they're in.
    struct VarGroup { std::string collection, name; };
    std::vector<VarGroup> varGroups;
    std::map<std::string, std::string> colorLinks;
    struct PlaneBounds { double u0, u1, v0, v1; }; // in the plane's own u, v, in part units
    std::map<std::string, PlaneBounds> planeBounds; // a plane resized by its handles, keyed as hiddenPlanes; others size to the part
    std::string firstCopyOnly; // a pattern being previewed in part: it makes just its first copy, at its real spacing. Never saved
    std::string keepBefore;    // a feature whose input the build keeps (Build::before), to pick from under its preview. Never saved
    std::vector<std::string> keepMade; // a variable pattern's own builds: these features' shapes as made go in Build::made. Never saved
    // Set on the copy the game mesh is built from when features are left out of it (gameMeshPart). Never saved. Parts from
    // other files are then built without what they leave out, and components and patterns stay where the whole part has
    // them: heldMoves, components' moves as Build::componentMoves; heldMiddles, the middle of what each pattern repeats;
    // heldMeasured, what the whole part measures.
    bool forGameMesh = false;
    Measured heldMeasured;
    std::map<std::string, std::array<double, 12>> heldMoves;
    std::map<std::string, std::array<double, 3>> heldMiddles;
    double scale = 1.0;       // uniform; a parameter edit, so UVs keep their real-world density
    double pxPerMeter = 1024;
    int paddingPx = 8;
    std::map<std::string, EdgeMode> edgeModes; // keyed by edgeKey(rootA, rootB)
    std::map<std::string, int> idCounters;     // saved too, so a deleted feature's id is never reused
    std::vector<Variable> variables;
    bool assembly = false;   // an assembly: Component and Mate features place other parts (file line assembly; .sasm)
    std::string folder;      // where the file is, to find components and the context by relative paths. Never saved
    // A part edited in an assembly: the assembly file (relative to `folder`) and the component that is this part. The
    // build then holds the other components, moved into this part's frame, as references its sketches can use
    // (Build::context); faces named "ctx/<component>/<root>". Saved only while a sketch uses them (file line context).
    std::string contextFile, contextComponent;
    std::vector<Configuration> configs; // empty: the part has just its one, unnamed state
    std::string activeConfig;           // the one whose values are live
    std::vector<Sketch> sketches;
    std::map<std::string, std::string> exprs;  // "scale" and "pxPerMeter" can be driven too
    std::vector<ViewCamera> cameras; // for looking through and rendering; they change nothing in the build
    int activeCamera = 0;            // the one F12 renders and Numpad 0 looks through
};

struct FaceRec {
    TopoDS_Face face;
    std::string id;      // unique now, e.g. "cylinder1/wall/s2"
    std::string root;    // survives splits, e.g. "cylinder1/wall"
    std::string feature; // feature that created the face
};

struct Issue {
    enum Sev { Info, Warn, Error } sev = Info;
    std::string msg;
    std::string target; // a sketch's or feature's id the message is about, so the app can open it ("Go to"); may be empty
    std::vector<std::string> roots; // faces it's about, which Go to picks and frames
    bool spot = false; double at[3] = {0, 0, 0}; // and the very place, in the model's space, which Go to frames closer
};

// The bones an assembly's mates give its game mesh: the root first, then one per component held by mates, after its
// parent. None at all when nothing is mated. In meters, as the mesh.
struct SkeletonBone {
    std::string name; // a mate's name in the tree; "root" for the first
    int parent = -1;
    std::array<double, 12> at{}; // 3x4, rows of rotation | translation; its own Y is the joint's axis
};
struct Skeleton {
    std::vector<SkeletonBone> bones;
    std::map<std::string, int> boneOf; // component id -> the bone that carries it; one not in it goes to the root
};

struct Build {
    bool ok = false;
    std::string error; // set when ok is false; the caller keeps its last good build
    TopoDS_Shape shape;
    std::vector<FaceRec> faces;
    std::vector<RefPlane> planes; // the plane features that could be worked out
    std::vector<RefAxis> axes;    // and the axis features
    std::vector<RefPoint> points; // and the point features
    Measured measured;            // and the measurements
    // Curve features (Project Curve): their wires, in the shape's units, and each wire as points for drawing.
    struct Curve { std::string id; TopoDS_Shape wires; std::vector<std::vector<std::array<double, 3>>> lines; };
    std::vector<Curve> curves;
    std::map<std::string, std::vector<std::vector<std::array<double, 3>>>> loftRings; // a loft with a centerline: its outline at each section
    std::vector<Issue> issues;
    // Sketch references whose model-edge name was gone and that were re-attached by place (skUpdateRefs): sketch id,
    // old key, new key. The app writes the new keys into its part, so the search runs once, not at every build.
    struct Reattached { std::string sketch; int ref; std::string was, now; };
    std::vector<Reattached> reattached;
    Part resolved; // the part with every expression evaluated and every sketch solved
    // Each mirror or pattern copy's move, by its name prefix "<feature>/<n>": a 3x4 matrix, rows of (rotation | translation),
    // in meters. Copied faces are named "<feature>/<n>/<original root>".
    std::map<std::string, std::array<double, 12>> copyMoves;
    // How each pattern runs, for its dimensions in the view, in meters: the middle of what it repeats, its steps along
    // each direction, its axis and turn per copy (radians), its curve's length, and every copy's number and middle,
    // those left out too.
    struct PatternShown {
        double center[3] = {0, 0, 0}, step[2][3] = {{0, 0, 0}, {0, 0, 0}}, at[3] = {0, 0, 0}, axis[3] = {0, 0, 1}, turn = 0, length = 0, length2 = 0; // length2: the second direction's line
        std::vector<std::pair<int, std::array<double, 3>>> spots;
    };
    std::map<std::string, PatternShown> patterns;
    std::map<std::string, std::array<double, 6>> revolveAxes; // a revolve round an axis outside its sketch: point (m), direction
    std::vector<std::pair<std::string, double>> featureMs; // how long each feature took, for the log; "(sketches)" first
    TopoDS_Shape before;            // with Part::keepBefore: the part just before that feature
    std::vector<FaceRec> beforeFaces;
    // Assemblies: each component's faces' materials, as its own part gives them, by the assembly's root; and each
    // component's solved move (3x4, rows of rotation | translation, meters), by component id.
    std::map<std::string, Material> componentMaterials;
    std::map<std::string, std::array<double, 12>> componentMoves;
    Skeleton skeleton;
    // A part edited in an assembly: the other components, in this part's frame, for its sketches to reference. Not part of
    // the shape: never meshed, exported or measured.
    TopoDS_Shape context;
    std::vector<FaceRec> contextFaces;
    // With Part::keepMade: each of those features' shapes as made, before being combined with the part.
    struct Made { TopoDS_Shape shape; std::vector<FaceRec> faces; Op op = Op::Union; };
    std::map<std::string, Made> made;
};
// The face of `b.before` a ray first meets (origin and direction in the mesh's units), or nullptr.
const FaceRec* faceAlongRay(const Build& b, const double origin[3], const double direction[3]);

// --- Variables and expressions (params.cpp) ---
// Expressions use + - * / ^, parentheses, pi, sin cos tan asin acos atan (degrees), sqrt abs min max
// floor ceil round pow, variable names, and fields of other shapes such as cylinder1.height.
// speed: a drag's change a pixel; under 0.01 it's a length, which follows the unit, unless it's a ratio.
struct FieldInfo { const char* key; const char* label; double speed; double min; double max = 1e300; bool ratio = false; };
std::vector<FieldInfo> fieldsOf(Kind kind);
std::vector<FieldInfo> fieldsOf(const Feature& f); // with those that depend on it: a loft's for each guide, and for each point with a length of its own
std::vector<int> outlinePoints(const Sketch& s);   // the points where its curves end, each place once
// A model edge where a curve's id goes (a guide, a centerline): its key and hint in one text, and back.
const char* const kEdgeCurvePrefix = "edge:";
std::string edgeCurveId(const PlaneRef& edge);
PlaneRef edgeCurveRef(const std::string& id);
bool edgeWire(const Part& part, const PlaneRef& edge, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, TopoDS_Wire& wire, std::string& why);
double* featureField(Feature& f, const std::string& key); // nullptr for an unknown key; "sides" is handled apart
bool wholeField(const Feature& f, const std::string& key); // takes only whole numbers: a pattern's count, a blend's segments
// Whole-number fields round a fraction half up, as the user asked: 1.5 is 2, 1.49 is 1. The 1e-9 keeps 2.4999999999 from
// an expression like 5/2 * 1 at 3.
inline double roundHalfUp(double v) { return std::floor(v + 0.5 + 1e-9); }
// The number on that decimal place nearest to v: 4.9 itself, not 4.900000000000004. `unit` is a power of ten. Divided by a
// whole power, never multiplied by a tenth: 3 * 0.1 isn't 0.3.
inline double onDecimals(double v, double unit) {
    const double place = std::round(std::log10(unit)), scale = std::pow(10.0, std::abs(place));
    return place < 0 ? std::round(v * scale) / scale : std::round(v / scale) * scale;
}
// A field's value dragged from `from` by `pixels` in all, `perPixel` each: on the decimal place one pixel changes. Adding
// each mouse move to the value left an error every time.
inline double draggedValue(double from, double pixels, double perPixel) {
    return pixels == 0 ? from : onDecimals(from + pixels * perPixel, std::pow(10.0, std::floor(std::log10(perPixel) + 1e-9)));
}
bool isValidVariableName(const std::string& name);
// Fills every driven field and variable value in place. On failure, says which field and why.
// waits: values that need a measurement not taken yet, or without a value, are left as they were and listed there instead
// of failing. owner: the feature's or sketch's id, or "part".
struct MeasureWait { std::string owner, field, measure, why; };
bool resolveParameters(Part& part, std::string* error, std::vector<MeasureWait>* waits = nullptr);
// Turns a Fillet feature into a Chamfer with its edges and size, or back. Its id and face names stay, and expressions using
// its values follow. False with why when its type has no match (blendSwitchRefusal).
bool switchBlend(Part& part, const std::string& id, std::string* why = nullptr);
std::string blendSwitchRefusal(const Feature& f); // empty: it can switch
// Evaluates one expression against a part, for showing live values and errors while typing.
bool evaluateInPart(const Part& part, const std::string& expr, double& out, std::string* error = nullptr);
bool variableValue(const Part& part, const std::string& name, double& out, std::string* error = nullptr);
// A number with a unit and nothing else ("3cm", "3 CM", "90deg", "1.5 rad"), as a plain number in the part's units
// (degrees for angles), so a value box keeps it as a number rather than an expression. Units: evaluate's unitAfter.
bool numberWithUnit(const Part& part, const std::string& text, double& out);
// Renames a variable and every use of it, so nothing that referenced it breaks.
bool renameVariable(Part& part, const std::string& oldName, const std::string& newName, std::string* error = nullptr);
int countVariableUses(const Part& part, const std::string& name);

// --- Formulas on sketches (formula.cpp) ---
std::string formulaInput(const std::string& typed); // Greek letters, a times sign, 12,5...: as the expressions are written
bool splitFormula(const std::string& text, std::string& name, std::string& expr, std::string* why = nullptr); // "F = m * g"
std::vector<std::string> formulaMissing(const Part& part, const std::string& expr); // the names it uses that aren't variables yet
std::string formulaText(const Part& part, const SkFormula& f);                      // as it's typed
std::string formulaLatex(const Part& part, const SkFormula& f, std::string* why = nullptr);
std::string formulaLatex(const Part& part, const std::string& name, const std::string& expr, int show, std::string* why = nullptr);
// Writes a typed formula: a new one, or the one with wanted's id. `made` are variables it needs, name and value. Gives
// its id, or 0 and why, with nothing changed.
int setFormula(Part& part, const std::string& sketch, const SkFormula& wanted, const std::string& typed, const std::vector<std::pair<std::string, std::string>>& made, std::string* why);

// --- Names people see (params.cpp) ---
// Ids are permanent and only ever climb, because history depends on them. What's shown is worked out from
// position, so numbers stay small and close up when something is deleted. A name of its own always wins.
std::string sketchName(const Part& part, const Sketch& s);
std::string featureName(const Part& part, const Feature& f);
// "Line2", "Circle1", "Arc1", "Point3" or "D4", numbered within its sketch; references aren't counted.
std::string sketchItemName(const Sketch& s, int id);
// A name as one word: spaces as underscores. Equations take "3D Path.D1" and "3D_Path.D1" alike.
std::string equationName(std::string name);
// Stored expressions hold ids; these convert for the text box. Both Sketch1.D2 and D2@Sketch1 can be typed.
std::string exprToDisplay(const Part& part, const std::string& text);
std::string exprToStored(const Part& part, const std::string& text);
// Replaces ids inside messages and face names with the names people see.
std::string idsToNames(const Part& part, const std::string& text);
// "Folder1"... by position among the folders, or its own name.
std::string folderName(const Part& part, const TreeFolder& f);
// Keeps folders whole: a feature between two of one folder, and in none of it, joins it; only a folder's first run of
// features stays in it; features and folders naming a missing folder leave it; folders left without features go.
void tidyFolders(Part& part);
// An annotation's key: "sketch1.d3" for a sketch's dimension, "extrude1.depth" for a feature's value, as expressions write them.
std::string annotKey(const std::string& host, const std::string& field);
std::string annotKey(const std::string& sketch, int id);
SkConstraint* annotationByKey(Part& part, const std::string& key); // the dimension, or the look of a feature's value; nullptr if there is none
void eachAnnotation(Part& part, const std::function<void(const std::string& key, SkConstraint& c)>& take); // shown and hidden ones, sketches first
std::vector<std::string> folderChain(const Part& part, const std::string& folder); // outermost first, ending with folder; empty for none
int folderFeatureCount(const Part& part, const std::string& folder); // its own and its subfolders'
// The features f is built from: those its fields, its sketches and the sketches they refer to name by id (faces,
// edges, planes, axes, bodies). Expressions aren't counted: their values don't wait for the build.
std::set<std::string> featureUses(const Part& part, const Feature& f);
// The first feature that would be built before one it uses, as "<user> uses <used>, ..."; empty when none.
std::string orderProblem(const Part& part);
// Moves features, and folders with all they hold, to stand before features[before] (features.size(): the end), into
// `folder` (empty: the top). They keep their order. Refused, with why and nothing changed, when a feature would come
// before one it uses, or a folder would go inside itself.
bool moveTreeItems(Part& part, const std::vector<std::string>& features, const std::vector<std::string>& folders, int before,
                   const std::string& folder, std::string* why = nullptr, const std::vector<std::string>& annotations = {}); // annotations, by key: no order, only a folder
std::string addTreeFolder(Part& part, const std::string& parent); // a new empty folder's id (tidyFolders drops it while empty)
// The index of the feature an unused sketch stands after in the tree, or -1 for before them all.
int sketchSlot(const Part& part, const Sketch& s);
void orderSketchesByTree(Part& part); // the sketch list in tree order (ids kept), so "earlier sketches" follow tree moves
// The index of the last feature the sketch sits on or refers to, or -1: it can't stand before that one.
int sketchNeeds(const Part& part, const Sketch& s);
// Empty clears back to the automatic name. Spaces become underscores. False, with why, if it can't be used.
bool renameItem(Part& part, std::string& nameField, const std::string& wanted, std::string* why);
// --- Named points (params.cpp) ---
void eachPointRef(Feature& f, const std::function<void(PlaneRef&)>& take);
int sketchStep(const Part& part, const Sketch& s); // the feature being built when the sketch is there: its first user, or the one after its place in the tree
// The named points there while features[step] is built. A sketch whose features are all suppressed isn't, nor is an unused one
// on something suppressed. points: the point features' places; without them, theirs are left at zero.
std::vector<NamedPoint> namedPoints(const Part& part, const std::vector<RefPoint>* points, int step, double scale);
std::string pointNameOf(const Part& part, const std::string& key); // the name a point key says, or its point has; empty if none
std::string pointIdKey(const Part& part, const std::string& name, int step, const std::string& skip = {}); // the one point it names, by id; empty if none or several
// Names a sketch's own point; empty takes the name off. By-name references follow a rename, unless another point still has the old name.
bool renameSketchPoint(Part& part, Sketch& s, int point, const std::string& wanted, std::string* why);

// --- Sketches (sketch.cpp) ---
struct SolveResult {
    bool ok = false;     // every constraint is satisfied
    int dof = 0;         // how many ways the sketch can still move; 0 is fully defined
    double residual = 0;
    std::vector<int> conflicting; // constraints that aren't satisfied: impossible together, shown red
    std::vector<int> redundant;   // satisfied, but saying again what earlier ones already say: shown yellow
    std::vector<int> free;        // points that can still move and curves whose radius can still change, sorted
};
// Pulls a point toward the cursor while solving; `hold` is a point that tries to stay put, and `more` are other points
// pulled along with it, so a dragged curve slides whole. A drag never leaves a sketch that solved breaking its constraints:
// where they don't let it follow, it stops.
struct SkPull { int point = 0; double x = 0, y = 0, z = 0; };
struct SkDrag { int point = 0; double x = 0, y = 0; int hold = 0; std::vector<SkPull> more; double z = 0; };
// Dragging a line, as SolidWorks does: it only moves across itself, by the cursor's move (du, dv) square to it, and
// keeps its direction. A line joined at an end keeps its own direction too, so that end slides along it. `at` holds
// where the points were when the drag began, so the move doesn't drift.
SkDrag skLineDrag(const Sketch& s, int line, const std::map<int, std::pair<double, double>>& at, double du, double dv);
SolveResult solveSketch(Sketch& sketch, const SkDrag* drag = nullptr);
const Sketch* findSketch(const Part& part, const std::string& id);
const SkPoint* findPoint(const Sketch& s, int id);
const SkEntity* findEntity(const Sketch& s, int id);
// Sketch space to world, including the plane's offset and the part's scale.
void sketchToWorld(const Sketch& s, double u, double v, double scale, double out[3], double w = 0); // w: off the sketch along its normal
// World to sketch space. Anything off the plane lands straight below itself, which is the projection.
void worldToSketch(const Sketch& s, const double world[3], double scale, double& u, double& v, double* w = nullptr); // w: how far off it was
// A 3D sketch's curve as points along it, in sketch units. Its arcs go the short way from start to end.
void skSpaceOutline(const Sketch& s, const SkEntity& e, std::vector<std::array<double, 3>>& out);
// A sketch's curves joined end to end as one wire, for a sweep's path or guide; what: what it is, for the error message.
std::string sketchPathWire(const Feature& f, const Sketch& s, double scale, TopoDS_Wire& out, const char* what);
// Builds the solid(s) for an Extrude or Revolve and names their faces. Returns an error message, or empty.
// axis: a revolve's axis from outside the sketch, in world space, as a point then a direction; null uses its sketch line.
// A sketch's in-plane axes, normal and origin, in sketch units (sketch.cpp).
void sketchPlaneAxes(const Sketch& s, gp_Dir& X, gp_Dir& Y, gp_Dir& N, gp_XYZ& base);
// The way an extrude goes, per unit of height above its sketch: the sketch's normal, or Feature.along slanted over it.
gp_XYZ extrudeAlong(const Feature& f, const gp_Dir& N);
// issues: where a selected region that's no longer in the sketch is reported.
// Planar Surface's faces, from a sketch or from closed edges on one plane (planeRefs); an error, or empty.
// Fill Surface and Blend Surface: the new body, its faces named, and warnings where it can't keep the contact asked for.
std::string buildPatchSurface(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale,
                              TopoDS_Shape& out, std::vector<FaceRec>& named, std::vector<Issue>& issues);
std::string buildPlanarSurface(const Feature& f, const Sketch* sketch, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale,
                               TopoDS_Shape& out, std::vector<FaceRec>& named);
// spine: a Sweep's path given as a wire (a curve feature's) instead of the path sketch. guides: its guide curves (guide.h).
std::string buildSketchSolid(const Feature& f, const Sketch& s, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const Sketch* path = nullptr, const double* axis = nullptr, std::vector<Issue>* issues = nullptr,
                             const TopoDS_Wire* spine = nullptr, const std::vector<TopoDS_Wire>* guides = nullptr);
// A closed area between a sketch's curves, as SolidWorks' Selected contours picks them. Curves crossing or meeting
// split the plane into these; nested profiles give a disc and a ring around it.
struct SkRegion {
    std::string key;        // the curves around it, each with the side it lies on ("12+,14-"), so it stays the same through edits
    bool automatic = false; // used when the feature picks none: inside an odd number of closed profiles
    std::vector<std::array<double, 6>> triangles; // its area in sketch coordinates, (u, v) three times, for picking
    // Its border, piece by piece: each a stretch of one sketch curve, by the curve's id and the stretch's start, a point
    // in its middle and its end, in sketch coordinates. Pieces meeting where curves cross share that point exactly, so
    // the view can fill the area along the curves as it draws them, at any zoom. Empty if a piece couldn't be traced.
    struct Piece { int curve = 0; double start[2] = {}, middle[2] = {}, end[2] = {}; };
    std::vector<Piece> border;
};
// Every closed area of the sketch's curves as the feature f sees them (a revolve leaves a separate axis line out).
// False, with why, when the curves can't be split into areas.
bool skRegions(const Sketch& s, const Feature& f, double scale, std::vector<SkRegion>& out, std::string* why = nullptr);
// The keys a feature uses now: its own picks, or the automatic ones when it has none.
std::vector<std::string> skRegionsUsed(const Feature& f, const std::vector<SkRegion>& regions);
// Pieces of one feature's solid merged into one, keeping their faces' names; faces on one surface become one. Names
// shared by faces that stay apart get /s1, /s2... False if the merge fails.
bool fuseNamed(const std::vector<TopoDS_Shape>& shapes, const std::vector<std::vector<FaceRec>>& names, const std::string& id,
               TopoDS_Shape& out, std::vector<FaceRec>& faces);
// A line from references, before scale: one straight edge, sketch line, axis or round face's axis; two points; two
// planes or flat faces, where they meet; or a point and a plane, through the point and square to the plane.
// Updates the references' hints, as computePlane does.
// The line of an axis reference's key, before scale: "0".."2" for X, Y, Z, an axis feature's id, or kRoundAxisPrefix and a
// round face's root for that face's own axis. dir has length 1.
bool axisLine(const std::string& key, const std::vector<FaceRec>& faces, const std::vector<RefAxis>& axes, double scale, gp_XYZ& at, gp_XYZ& dir);
bool computeAxis(const Part& part, std::vector<PlaneRef>& refs, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double origin[3], double dir[3], std::string* why);
// A point feature's place, before scale and before its X, Y, Z offset: from no reference (the origin), points (their
// middle), a line, face or plane (its middle), two lines, a line and a plane or three planes (where they meet), or a point
// with a line or a plane (where it lands on it). Updates the references' hints.
std::vector<TopoDS_Edge> edgesWithKey(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key); // every edge a key names
// A Measure feature's value (measure.cpp), before scale, or degrees. Updates its references' hints.
bool computeMeasure(const Part& part, Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double& out, std::string* why);
bool computePoint(const Part& part, std::vector<PlaneRef>& refs, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double at[3], std::string* why);
// The sketch's closed profile as world-space triangles (9 numbers each), with its holes. False if it isn't a valid profile.
bool skProfileTriangles(const Sketch& s, double scale, std::vector<std::array<double, 9>>& out);
// The curves of the sketch's closed profile, without the kernel: every curve that isn't construction, when each of
// their ends meets exactly one other (circles and ellipses close alone). False, and none, when a curve ends loose or
// three meet. Cheap enough for every step of a drag; the view fills inside them by the even-odd rule.
bool skProfileCurves(const Sketch& s, std::vector<int>& curves);
// A solid through two or more single closed profiles, in order. Returns an error message, or empty.
std::string buildLoft(const Feature& f, const std::vector<const Sketch*>& sections, double scale, TopoDS_Shape& solid, std::vector<FaceRec>& faces, const LoftOptions* options = nullptr);
inline std::vector<std::string>& guidesOf(Feature& f) { return f.kind == Kind::Loft ? f.loftGuides : f.sections; } // a sweep's or a loft's guide curves
inline const std::vector<std::string>& guidesOf(const Feature& f) { return f.kind == Kind::Loft ? f.loftGuides : f.sections; }
// Names a guided loft's faces, as a plain one's: <id>/side/<n>, /start, /end.
void nameLoft(const std::string& id, const LoftMaker& mk, std::vector<FaceRec>& faces);
// --- Surfaces (surface.cpp) ---
// The sketch's curves as kernel edges in world space (meters), each with its curve's id; construction curves and the
// curve `skip` (a revolve's axis) are left out. Error message, or empty (sketch.cpp).
std::string sketchCurveEdges(const Sketch& s, double scale, int skip, std::vector<std::pair<int, TopoDS_Shape>>& out);
gp_Dir sketchNormal(const Sketch& s); // the way a sketch's plane faces, as its extrudes go
// True when a sweep's path turns sharply where two of its pieces meet; such a path is swept mitered (MakePipeShell).
bool spineHasCorner(const TopoDS_Wire& spine);
// A surface Extrude, Revolve or Sweep of `sketches[0]`'s curves, or a surface Loft through every sketch in order: a
// shell per chain of curves, faces named <id>/side/e<curve id>. axis: as buildSketchSolid's. Error message, or empty.
std::string buildSurfaceFeature(const Feature& f, const std::vector<const Sketch*>& sketches, const Sketch* path, const double* axis, double scale,
                                TopoDS_Shape& out, std::vector<FaceRec>& faces, const std::vector<TopoDS_Wire>* guides = nullptr, const LoftOptions* loft = nullptr);
// What a feature's thickness makes (Feature::ThinMake bits), 0 without one.
int thinMakes(const Feature& f);
// A thin wall's chosen sides as surface bodies, copied from the wall's own faces, so they match it at every corner and
// end. Named <id>/side1/.. and <id>/side2/..; a wall lying on its curves has side1 only, its far one.
void wallSides(const Feature& f, int makes, const TopoDS_Shape& wall, const std::vector<FaceRec>& wallFaces, TopoDS_Shape& out, std::vector<FaceRec>& faces);
// The part split into its solids and its surface bodies (shells and faces outside any solid), each with its faces.
// Either can come back null. sheetsOnly: true when there are no solids.
void splitBodies(const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, TopoDS_Shape& solids, std::vector<FaceRec>& solidFaces,
                 TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces);
// Puts solids and surface bodies back into one shape (a compound when both are there).
void joinBodies(TopoDS_Shape& shape, std::vector<FaceRec>& faces, const TopoDS_Shape& solids, const std::vector<FaceRec>& solidFaces,
                const TopoDS_Shape& sheets, const std::vector<FaceRec>& sheetFaces);
// Thicken, Knit and Offset surface. Each takes the part's surface bodies (sheets, which lose the bodies used up) and its
// solids' faces (which Knit and Offset can copy), and makes one body: `made`, a solid or a surface body (madeIsSolid).
// The caller merges a solid with the part or keeps it apart, by f.op. Error message, or empty.
std::string applyThicken(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                         TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues);
std::string applyKnit(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                      TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues);
std::string applyOffsetSurface(const Feature& f, double scale, TopoDS_Shape& sheets, std::vector<FaceRec>& sheetFaces, const std::vector<FaceRec>& solidFaces,
                               TopoDS_Shape& made, std::vector<FaceRec>& madeFaces, bool& madeIsSolid, std::vector<Issue>& issues);
// A body's copy, sharing nothing with it; `faces` (its own) are pointed at the copy's and keep their names.
TopoDS_Shape copyBody(const TopoDS_Shape& body, std::vector<FaceRec>& faces);
// Faces in the order their names number them, by where they are (model.cpp's byPosition).
std::vector<size_t> facesByPosition(const std::vector<TopoDS_Face>& faces);
// A pattern's direction or axis, in world space, from its reference or its axis setting. False, with why, if it can't be found.
bool patternAxis(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, const std::vector<RefAxis>& axes, double scale, double origin[3], double direction[3], std::string* why);
// A curve, sketch driven, fill or table pattern's copies as moves in meters, the source itself not among them. center:
// the middle of what's repeated, in meters. False with why when it has nothing to go by; notes get warnings.
bool patternMoves(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale,
                  const gp_XYZ& center, std::vector<gp_Trsf>& out, std::string* why, std::vector<Issue>* notes, double* length = nullptr, bool fromCenter = false); // fromCenter: a curve's copies run on from center when it lies on the curve
// A linear pattern's signed step in meters along its direction: f.spread and f.b read against the line in f.planeRefs[0]
// (its length, and how far center is from its end). False with why.
bool patternSpacing(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, int count, const gp_XYZ& center, const gp_XYZ& direction, double& step, std::string* why, double* length = nullptr);
// A point feature's points along its curve, before scale and its own offset. False with why.
bool pointsAlong(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, std::vector<RefPoint>& out, std::string* why, std::vector<Issue>* notes, double* length = nullptr);
// Whose point it is: point2's own, or one of its others, point2/3. Not a pattern's copy of one.
inline bool isPointOf(const std::string& pointId, const std::string& feature) { return pointId.compare(0, feature.size(), feature) == 0 && (pointId.size() == feature.size() || pointId[feature.size()] == '/'); }
// Move/Copy Body's move in meters, center being the bodies' middle. False with why.
bool moveBodyTrsf(const Part& part, const Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, const gp_XYZ& center, gp_Trsf& out, std::string* why);
// An inserted part's shape at its own origin, copied, its faces named "<f.id>/<root>", with their materials by that root.
bool insertedPart(const Part& part, const Feature& f, TopoDS_Shape& shape, std::vector<FaceRec>& faces, std::map<std::string, Material>& materials, std::string& error);
std::string insertedPartKey(const Part& part, const Feature& f); // what the rebuild cache sees of the file
// A fill pattern's spots inside a boundary given as segments (x0, y0, x1, y1), around (cx, cy), which is left out: rows
// spacing apart at angle degrees, each shifted so neighbors in two rows are stagger degrees apart (layout 0),
// or rings (layout 1); margin kept from the boundary. At most limit, setting capped when more would fit.
std::vector<std::pair<double, double>> fillPatternSpots(const std::vector<std::array<double, 4>>& segments, double cx, double cy, double spacing, double stagger, double margin,
                                                        double angle, int layout, int limit, bool& capped);
// --- Pattern tables as a spreadsheet: working cells out in params.cpp, changing the table in table.cpp ---
using TableRows = std::vector<std::vector<TableCell>>;
struct CellRef { int row = 0, col = 0; bool fixRow = false, fixCol = false; }; // from 0; fixed: written with a $, so it stays when filled
size_t cellRefAt(const std::string& text, size_t at, CellRef* out = nullptr);  // where the cell written at `at` (A1, $B$12) ends; `at` when none is
std::string columnName(int col);                                               // A, B... Z, AA
std::string cellName(const CellRef& ref);
bool variableNamed(const Part& part, const std::string& name);
// A cell's value, its formula using i (the row's number), variables, fields and the table's other cells.
bool evaluateCell(const Part& part, const TableRows& rows, int row, int col, double& out, std::string* error = nullptr);
bool refreshTable(const Part& part, TableRows& rows, std::string* error = nullptr); // every formula's value again; false with the first that fails
// Text as typed or pasted into a cell: a number (12.5, 12,5, 50%), or a formula, with or without its =. Not worked out yet.
TableCell cellFromText(const Part& part, const std::string& text);
std::string shiftCells(const Part& part, const std::string& expr, int rows, int cols); // its cells moved on, but for the $ ones
// Each leaves the table as it was and says why when a cell wouldn't work.
bool addTableRow(const Part& part, TableRows& rows, bool step, std::string* why); // the last row again, its formulas moved on; step: its numbers going on as the last two rows do
bool fillTableDown(const Part& part, TableRows& rows, int row, int col, int last, std::string* why); // adds the rows it needs
bool pasteTable(const Part& part, TableRows& rows, int row, int col, const std::string& text, std::string* why); // tab-separated, as Excel copies; adds rows too
// Formulas using what's removed keep its value, and the others follow the cells that move.
void removeTableRow(const Part& part, TableRows& rows, int row);
void removeTableColumn(const Part& part, TableRows& rows, int col);
// Where "name = expression" has its =: outside brackets and not part of a comparison. npos when it has none.
size_t assignmentSign(const std::string& text);
// An expression with i alone among its names, for what isn't a table.
bool evaluateWithIndex(const Part& part, const std::string& expr, int i, double& out, std::string* error = nullptr);

// --- Editing operations ---
// Every interface calls these, so the rules live in one place and a future VR front end can share them.
int skAddPoint(Sketch& s, double x, double y, double z = 0);
int skAddLine(Sketch& s, int p0, int p1);
int skAddCircle(Sketch& s, int center, double r);
int skAddArc(Sketch& s, int center, int start, int end); // the radius comes from center to start
std::vector<int> skAddRectangle(Sketch& s, double x0, double y0, double x1, double y1); // its four lines
bool skCircleThrough(double ax, double ay, double bx, double by, double cx, double cy, double& cu, double& cv); // false when the three are in line
int skAddArcThrough(Sketch& s, int a, int b, double cx, double cy); // from a to b through (cx, cy). 0 when the three are in line
// Corners a, b, then the corner across from a. Each line keeps its opposite parallel. Returns the four lines.
std::vector<int> skAddParallelogram(Sketch& s, int a, int b, int c);
// A rectangle held around a center point by its construction diagonals. Returns its four lines: the corner at (u, v) is the first point of the third.
std::vector<int> skAddCenterRectangle(Sketch& s, int center, double u, double v);
// A slot around a construction center line from a to b, `r` being half its width. Returns the center line first.
std::vector<int> skAddSlot(Sketch& s, int a, int b, double r);
// The same, given the center line's midpoint and one end.
std::vector<int> skAddCenterSlot(Sketch& s, int mid, int end, double r);
// A slot around a construction arc from a to b through (cx, cy). Returns the center arc first, or nothing if r doesn't fit inside it.
std::vector<int> skAddArcSlot(Sketch& s, int a, int b, double cx, double cy, double r);
bool skMidpoint(const Sketch& s, const SkEntity& e, double& x, double& y, double* z = nullptr); // a line's or an arc's middle; false for other curves
int skAddConstraint(Sketch& s, ConType type, int a, int b = 0, double value = 0, double value2 = 0, double value3 = 0);
// A fillet between two of a 3D sketch's lines at the corner they share: an arc tangent to both, with its radius dimension.
// The arc's id, or 0 and why.
int skSpaceFillet(Sketch& s, int corner, double radius, std::string* why);
// A flat copy of part of a 3D sketch, for its dimensions: the curves and points `ids` names, with their ids, on the plane
// they lie in (or the one nearest facing `toward`). False when they don't lie in one plane.
int skSpaceArcThrough(Sketch& s, int a, int b, double x, double y, double z, std::string* why = nullptr); // in a 3D sketch, from a to b through (x, y, z), under half a turn. 0 and why when it can't
bool skFlatten(const Sketch& s, const std::vector<int>& ids, const double toward[3], Sketch& out);
// Simple solids made from a sketch each, for the examples and the tests, since Argon has no primitives: each adds its
// sketch ("<id>_sketch") and its feature to the part, and returns the feature. (x, y, z) is the base's center, and
// the shape stands up z, tipped about the world X axis by tiltDeg. Blocks and cylinders are extrudes; cones, spheres
// and tori are revolves, centered on (x, y, z) for the last two.
Feature& addBlock(Part& p, const std::string& id, Op op, double x, double y, double z, double sx, double sy, double sz);
Feature& addCylinderShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r, double h, double tiltDeg = 0);
Feature& addConeShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r1, double r2, double h, double tiltDeg = 0);
Feature& addSphereShape(Part& p, const std::string& id, Op op, double x, double y, double z, double r);
Feature& addTorusShape(Part& p, const std::string& id, Op op, double x, double y, double z, double ringR, double tubeR, double tiltDeg = 0);
// A face of such a shape by what it is: "top", "bottom", "wall", and a block's "front", "back", "left" and "right"
// (toward -y, +y, -x, +x). Empty if the part has no such shape or face.
std::string shapeFace(const Part& p, const std::string& id, const std::string& role);
// b the mirror image of a about the line `axis`, construction or not: two points, or two curves of one type (not
// equation curves). Added to the Symmetric relation already about that axis, if there's one. Lines and control curves
// pair their ends as they lie now. Returns the relation's id, or 0 if the axis isn't a line or a and b can't pair.
int skAddSymmetric(Sketch& s, int a, int b, int axis);
// The point pairs a mirror pair holds (a's, b's), from its curves when they're curves (looked up by `ent`). True when
// their radii must match too: a circle's, an ellipse's other axis.
bool skMirrorPoints(const SkEntity* ea, const SkEntity* eb, const SkMirrorPair& m, std::vector<std::pair<int, int>>& out);
// Every point or curve id a relation names: a, b, axis, its path, its mirror pairs, OffsetEnd's curve.
std::vector<int> skConstraintIds(const SkConstraint& c);
// Renames them all through `to`.
void skMapConstraintIds(SkConstraint& c, const std::function<int(int)>& to);
// What's left of a relation once the ids `gone` says are deleted: a Symmetric relation loses only the pairs they're
// in. True when the whole relation goes.
bool skConstraintLoses(SkConstraint& c, const std::function<bool(int)>& gone);
// Every relation on something deleted goes, as skConstraintLoses says (a Symmetric relation keeps its other pairs).
void skDropConstraintsOn(Sketch& s, const std::function<bool(int)>& gone);
// Brings a sketch read from an older file to how relations are now: Symmetric pairs in `pairs`, one relation per axis,
// and Equal between two joined pen segments moved to their handles (value2 1 marks a newer Equal of their lengths).
void skUpgradeSketch(Sketch& s);
int skAddPolygon(Sketch& s, int center, double u, double v, double sides, const std::string& sidesExpr = ""); // a corner at (u, v). Returns the polygon's id
const SkPolygon* skPolygonOf(const Sketch& s, int entity); // the polygon a line or its circle belongs to
int skAddEllipse(Sketch& s, int center, int axisEnd, double otherRadius);
int skAddControlCurve(Sketch& s, SkType type, const std::vector<int>& points); // Bezier or Nurbs through these control points, ends first and last. 0 if under 3
int skAddEquationCurve(Sketch& s, const std::string& x, const std::string& y, const std::string& t0, const std::string& t1); // shaped once parameters are resolved
// A spiral (flat) or helix (rising along the sketch's normal) around (cx, cy), starting at this diameter: an equation
// curve whose functions are written from its settings, which skShapeParams lists. Values are stored expressions.
int skAddShapedCurve(Sketch& s, int shape, double cx, double cy, double diameter);
// A spiral's or helix's settings, in the order a panel shows them. The mode picks which of them it's defined by:
// helix 0 pitch and turns, 1 height and turns, 2 height and pitch; spiral 0 pitch and turns, 1 end diameter and turns.
struct SkShapeParam { const char* key; const char* label; };
std::vector<SkShapeParam> skShapeParams(int shape, int mode);
// Writes a spiral's or helix's eqX, eqY, eqZ, eqT0 and eqT1 from its eqParams. A custom curve is left alone.
void skShapeEquations(SkEntity& e);
std::vector<int> skCurvePoints(const SkEntity& e); // every point a curve uses
// A Bezier or NURBS's control points, ends first and last, with a repeat left out: a Bezier segment's missing handle is
// stored as its own anchor, so [a, a, hb, b] is the quadratic [a, hb, b] and [a, a, b, b] is straight.
std::vector<int> skControlIds(const SkEntity& e);
// Pen-tool Bezier segments: a cubic from anchor a to anchor b, with a's handle ha and b's handle hb (0 for none).
// Consecutive segments share their anchor. Tangent between two of them aligns their handles there; Equal between the two
// handle points makes them as long (older files had Equal between the segments: skUpgradeSketch moves it to the handles).
int skAddBezierSegment(Sketch& s, int a, int ha, int hb, int b);
inline bool skIsBezierSegment(const SkEntity& e) { return e.type == SkType::Bezier && e.ctrl.size() == 2; }
// A segment's handle at its end (atEnd) or start, 0 when it has none there.
inline int skHandleAt(const SkEntity& e, int anchor, bool atEnd) {
    if (!skIsBezierSegment(e)) return 0;
    const int end = atEnd ? e.p1 : e.p0, h = e.ctrl[atEnd ? 1 : 0];
    return end == anchor && h != anchor ? h : 0;
}
// Where a joint between two control curves is: a's end meeting b's start first, since a closed path of two shares both
// ends, then any end they share. 0 if none.
inline int skJointOf(const SkEntity& a, const SkEntity& b) {
    if (a.p1 == b.p0) return a.p1;
    if (a.p0 == b.p0 || a.p0 == b.p1) return a.p0;
    if (a.p1 == b.p1) return a.p1;
    return 0;
}
// When `point` is a segment's handle (not left at its anchor): the segment, and the anchor it pulls on. False otherwise.
bool skBezierHandle(const Sketch& s, int point, int& curve, int& anchor);
// The segments' handles at this anchor, with the segment each belongs to.
std::vector<std::pair<int, int>> skHandlesAt(const Sketch& s, int anchor);
// Takes a handle back into its anchor, so that end of the segment goes straight. Drops Tangent and Equal joints there.
void skRemoveBezierHandle(Sketch& s, int handle);
// Splits a segment where it passes nearest (u, v) into two that keep its shape, joined by Tangent. The new anchor, or 0.
int skSplitBezier(Sketch& s, int curve, double u, double v);
// A reference's point that a curve uses as its own gets its own point instead, joined to it by Coincident, so the
// relation shows and can be deleted. Older files drew curves straight from the reference.
void skDetachRefPoints(Sketch& s);
// Makes `gone` the same point as `keep`: everything that used it uses keep, and relations that now say nothing go.
// False, changing nothing, for a reference's point, a point that text, a pattern, offset or polygon makes, or when a
// curve uses both (it would shrink to nothing).
bool skMergePoints(Sketch& s, int keep, int gone);
// A control point added to a Bezier or NURBS where it passes nearest (u, v), the free ones moved so its shape stays.
// The new point's id, or 0 if it isn't one or a Bezier already has 25.
int skInsertControlPoint(Sketch& s, int curve, double u, double v);
// A control curve's shape from its control points. Nurbs here is a cubic clamped uniform B-spline with equal weights.
void skControlCurve(SkType type, const std::vector<std::pair<double, double>>& control, int segments, std::vector<std::pair<double, double>>& out);
// A free curve as a line through points along it.
void skCurvePolyline(const Sketch& s, const SkEntity& e, std::vector<std::pair<double, double>>& out);
// Any curve as a polyline, arcs, circles and ellipses too (skCurvePolyline is for lines and free curves only).
void skOutline(const Sketch& s, const SkEntity& e, std::vector<std::pair<double, double>>& out);
// A path: a Path Length (its curves in `path`), which a curve pattern can follow by its id. Null for anything else.
const SkConstraint* skPathOf(const Sketch& s, int id);
// How long what a curve pattern follows is: a path, or a curve and those joined to it. whole: a path's curves all join.
double skFollowedLength(const Sketch& s, int guide, bool* whole = nullptr);
// The curves it follows: a path's, or the curve and those joined to it (none of skip).
std::vector<int> skFollowedCurves(const Sketch& s, int guide, const std::vector<int>& skip = {});
// An equation curve's points, for these expressions, with the current variables. False with why if they can't be evaluated.
// eqParams ox, oy, oz move it (its Location); at, a point id of `sketch`, measures that from the point.
bool equationSamples(const Part& part, const SkEntity& e, std::vector<double>& out, std::string* why, std::vector<double>* zs = nullptr, const Sketch* sketch = nullptr);
void skCopyGroupValues(Sketch& to, const Sketch& resolved); // takes the values resolving parameters gave a copy of this sketch
// Offsets lines, arcs and circles, joined ones as a chain whose corners meet. A closed chain goes outward by default.
// Returns its id, or 0 with why.
int skAddOffset(Sketch& s, const std::vector<int>& sources, double value, std::string* why);
const SkOffset* skOffsetOf(const Sketch& s, int entity); // the offset a curve was made by
bool offsetDimShape(const Sketch& s, const SkOffset& off, SkConstraint& c); // points c at what an offset's dimension measures
double offsetDimDistance(const SkConstraint& c);              // the distance an offset's dimension gives
void setOffsetDimDistance(SkConstraint& c, double d);
std::vector<int> skConnectedCurves(const Sketch& s, int entity); // the curve and everything joined to it, construction aside
// Brings groups of curves in line with their values, after parameters are resolved. True if the sketch changed.
bool skApplyGroups(Sketch& s);
// Sketch text (text.cpp). skAddText lays `text` along curve (0: from anchor, or the origin) and returns its id, or 0 with why.
int skAddText(Sketch& s, const std::string& text, int curve, int anchor, double height, std::string* why);
const SkText* skTextOf(const Sketch& s, int item);  // the text a curve or point was made by (not its guide or anchor)
bool skApplyTexts(Sketch& s);                        // rebuilds texts whose guide or values moved. True if anything changed
void skDeleteText(Sketch& s, int id);                // the text and everything it made
bool skIsTextItem(const Sketch& s, int item);        // a point or curve a text made
// Mirror and patterns (pattern.cpp). skMirror copies the curves and lone points among `ids` across the line `axis`, each
// copied point tied to its source by Symmetric (a circle or ellipse by Equal too), so the copy follows; a point on the
// axis is shared, and kept on it. Returns the copies, or nothing with why.
std::vector<int> skMirror(Sketch& s, const std::vector<int>& ids, int axis, std::string* why);
// A pattern of the curves and lone points among `ids`. Linear: along the line `dirOrCenter` (0: the sketch's x).
// Circular: around the point `dirOrCenter`. Returns its id, or 0 with why.
int skAddPattern(Sketch& s, const std::vector<int>& ids, bool circular, int dirOrCenter, double count, double spacingOrAngle, std::string* why);
// Any kind, with its settings given (its id, sources and copies are filled in). Returns its id, or 0 with why.
int skAddPatternOf(Sketch& s, const std::vector<int>& ids, const SkPattern& settings, std::string* why);
const SkPattern* skPatternOf(const Sketch& s, int item); // the pattern a copied curve or point belongs to (not its sources)
bool skPatternStep(const Sketch& s, const SkPattern& p, bool second, double& du, double& dv, std::string* why = nullptr, double* dw = nullptr); // linear: from one copy to the next
void skBakePatternStep(const Sketch& s, SkPattern& p, bool second); // linear: an even spread, percentage or total becomes the plain spacing it gives
struct SkPatternSpot { int key; double u, v, w = 0; };
std::vector<SkPatternSpot> skPatternSpots(const Sketch& s, const SkPattern& p); // where every copy's middle goes, the skipped ones' too
void skPatternSources(const Sketch& s, const SkPattern& p, std::vector<int>& points, std::vector<int>& curves); // what each copy copies, in its order
double skPatternTurn(const SkPattern& p); // circular: degrees from one copy to the next
bool skApplyPatterns(Sketch& s);                          // lays every pattern out again. True if anything changed
void skDeletePattern(Sketch& s, int id);                  // the pattern and its copies; the sources stay
bool skIsDerivedItem(const Sketch& s, int item);          // made by a text or a pattern: placed by it, not solved
// Move/Copy/Rotate/Scale/Stretch Entities: the points of the curves and points `ids` go to c + d + R(angle) * S * (p - c).
// keepRelations off splits points shared with curves that stay and drops the relations tying what moves to what stays
// (Fix included); keepDimensions does the same for dimensions. Relations inside the selection always stay: a turn swaps
// or drops Horizontal and Vertical, a scale re-measures the dimensions inside it. copy moves new copies instead; stretch
// moves only the points given (and the curves' own), never splitting, so joined curves stretch. References, pattern and
// text items are skipped, as equation curves are when turned or scaled. Returns what moved and what was dropped.
struct SkTransform { double cx = 0, cy = 0, dx = 0, dy = 0, angle = 0, sx = 1, sy = 1; }; // angle in degrees
struct SkTransformResult { std::vector<int> items; int removedRelations = 0, removedDimensions = 0, heldByExpression = 0, skipped = 0; };
SkTransformResult skTransform(Sketch& s, const std::vector<int>& ids, const SkTransform& t, bool keepRelations, bool keepDimensions, bool copy, bool stretch);
void skUpdateDriven(Sketch& s); // driven dimensions take the sizes the sketch has now
struct SkFont { std::string file, name; };
std::vector<SkFont> skFonts();                       // the fonts that can be used, the built-in one first
void skDeleteConstraint(Sketch& s, int id);
// Puts a sketch on a flat face, looking from outside the part. With keepFrame, it only moves to
// follow the face and keeps its origin and direction as close as it can. False if the face isn't flat.
bool sketchAttachToFace(Sketch& s, const TopoDS_Face& face, const std::string& root, double scale, bool keepFrame);
// Scissors: removes the piece of a curve around (u, v), between its nearest crossings with other
// curves. Trimmed ends at the same crossing share one point, so overlapping shapes join into one
// outline. A curve with no crossings is deleted. Returns false if there's nothing to trim.
bool skTrim(Sketch& s, int entity, double u, double v);
// Sketch fillet (an arc tangent to both curves) or chamfer (a line) at a corner point where two curves meet, as
// SolidWorks. Lines, arcs and Beziers; each is cut back and keeps its shape (an arc its circle). The corner stays behind
// as a lone point, kept where lines and arcs still cross (a Bezier doesn't reach it anymore), so dimensions to it hold.
// size: the radius, or how far from the corner, straight; 0 or less picks one from the curves and returns it. linkTo: another corner's size constraint
// (out.size) to follow, so several corners change together. Returns the new curve, or 0 with why. A curve too big for
// its lines is still made, with why saying so.
struct SkCornerBlend { int curve = 0, size = 0; int lines[2] = {0, 0}; };
int skCornerBlend(Sketch& s, int point, bool chamfer, double& size, int linkTo, SkCornerBlend& out, std::string* why);
// A sketch fillet or chamfer as it stands, read from the sketch's shape and relations rather than stored, so old sketches
// have it too: the curves it joins, the points it shares with them, and the corner point left behind (0: none found).
struct SkCorner { int curve = 0; bool chamfer = false; int curves[2] = {0, 0}, ends[2] = {0, 0}; int point = 0; };
bool skCornerOf(const Sketch& s, int curve, SkCorner& out);
// Takes a sketch fillet or chamfer away: its curves run on to the corner they had. Corners that followed its size keep it.
// Returns the corner point, or 0 with why and the sketch unchanged.
int skRestoreCorner(Sketch& s, int curve, std::string* why);
// After sources changed kind, number or points: each copy follows with the ids it had, instead of being made anew.
void skCarryCopies(Sketch& s, const Sketch& before);
// Turns fillets into chamfers of the same size and chamfers into fillets, keeping their curves' and dimensions' ids.
// False with why and the sketch unchanged; true with why when one is too big for its curves.
bool skSwitchCorners(Sketch& s, const std::vector<int>& curves, std::string* why);
// Deletes a curve with the constraints on it and any point nothing uses anymore.
void skDeleteEntity(Sketch& s, int id);
void skDeletePoint(Sketch& s, int id); // also deletes the curves using it
// Copy and paste. skCopy takes the picked curves with their points, picked points, and the constraints, dimensions,
// polygons and offsets wholly among them, into a loose Sketch in sketch coordinates; references and anything tied to
// what's left behind are dropped. skPaste inserts it with new ids, moved by (dx, dy), and returns the pasted curves and
// lone points, to select.
Sketch skCopy(const Sketch& s, const std::vector<int>& ids);
std::vector<int> skPaste(Sketch& s, const Sketch& clip, double dx, double dy);
// Adds the fitting dimension for a selection at its current size. One line: its length. One circle or arc: its radius.
// Two points: their distance. A point and a line: the distance between them. Two lines: their angle, or the distance if
// parallel. A circle or arc counts as its center with anything else. Three points: the angle at the first. Returns its id, or 0.
int skSmartDimension(Sketch& s, const std::vector<int>& selected);
// A Distance's ends may be circles or arcs: their centers, or a point's own id.
int skCenterOf(const Sketch& s, int id);
bool skIsRing(const Sketch& s, int id); // a circle or arc a Distance can measure from
// What a Distance measures now, by its arcCond, and the two spots it runs between (dirU, dirV picks the way when the centers meet).
double skMeasureDistance(const Sketch& s, const SkConstraint& c);
bool skDistanceEnds(const Sketch& s, const SkConstraint& c, double dirU, double dirV, double& au, double& av, double& bu, double& bv);
// References to the model. `near` is a world point saying which edge or end was meant. Both return 0 when
// there's nothing to reference; only straight edges and circles facing the sketch can come in whole.
int skAddVertexRef(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, const double near[3], double scale);
int skAddEdgeRef(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::string& key, const double near[3], double scale);
// How far off a flat sketch's plane the corner behind a point reference really is, before scale: every corner its key
// could mean there, going up the normal (SkRef.level picks one). Empty for what isn't the model's, or when it's gone.
std::vector<double> skRefHeights(const Sketch& s, const std::string& key, double u, double v, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale);
// Moves references to where the model is now. True if any moved. Lists those whose edge is gone in `missing`; they stay put.
// sketches: the part's, for references to another sketch's points; without them those stay where they are.
// planes, axes: the part's plane and axis features, for references to them; base planes and the X, Y, Z axes need none.
bool skUpdateRefs(Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, double scale, std::vector<std::string>* missing = nullptr, const std::vector<Sketch>* sketches = nullptr, const std::vector<RefPlane>* planes = nullptr, const std::vector<RefAxis>* axes = nullptr,
                  std::vector<std::tuple<int, std::string, std::string>>* reattached = nullptr); // lost model-edge names re-attached: ref index, old, new
// An axis in the sketch, keyed kRefAxisPrefix, which follows it: a construction line where it lies along the sketch
// (projected onto it), or a fixed point where it pierces a sketch it stands across. `axis` is "0".."2" for X, Y, Z or
// an axis feature's id. Returns the line's or point's id, or 0 if the axis is missing.
int skAddAxisRef(Sketch& s, const std::string& axis, const std::vector<RefAxis>& axes);
// A construction line where a plane cuts the sketch, keyed kRefPlanePrefix, which follows the plane. `plane` is "0".."2"
// for the base planes or a plane feature's id. Returns the line's id, or 0 if the plane is missing or parallel to the sketch.
int skAddPlaneRef(Sketch& s, const std::string& plane, const std::vector<RefPlane>& planes);
// A fixed point at another sketch's point, projected onto this sketch, which follows it: 0 if that point is missing.
int skAddSketchPointRef(Sketch& s, const Sketch& other, int pointId, double scale);
// The same for another sketch's line, circle or arc, as seen along this sketch's normal: a construction curve that
// follows it, keyed kSketchCurvePrefix. An arc gives its whole circle, as a model edge does; a tilted circle is an
// ellipse, and one seen edge-on a line. Returns the curve's id, or 0 for any other curve, which would need a spline.
int skAddSketchCurveRef(Sketch& s, const Sketch& other, int curveId, double scale);
// Where another sketch's line, circle, arc or ellipse goes through this sketch's plane: which 0 or 1, since a curve can
// cross it twice. The reference is a fixed point there that follows the curve, so a profile drawn on it meets it exactly.
inline const char* const kSketchPiercePrefix = "skpierce|"; // an SkRef key: this, the sketch's id, "|", the curve's id, ".", which
bool skPierce(const Sketch& s, const Sketch& other, int curveId, int which, double scale, double& u, double& v);
int skAddPierceRef(Sketch& s, const Sketch& other, int curveId, int which, double scale);
// The outlines of the part's curved faces as seen along the sketch's normal, where no real edge exists:
// a cylinder or cone's side lines, a sphere's circle. Use `key` with skAddEdgeRef or skAddVertexRef.
struct SkOutline { std::string key; bool circle = false; double u0 = 0, v0 = 0, u1 = 0, v1 = 0, r = 0; };
std::vector<SkOutline> skOutlines(const Sketch& s, const std::vector<FaceRec>& faces, double scale);
// The same idea for the CAD view: where curved faces turn edge-on to this viewing direction, in world space.
std::vector<std::array<double, 6>> viewTangentLines(const std::vector<FaceRec>& faces, const double view[3]);
// An extrude's start (Feature.startType), before extrudeEnd: sets f.startOffset to where a flat start lies along the
// sketch's normal, or, for a face or plane that isn't parallel to the sketch, fills `surface` (in meters) with the faces
// the start lies on instead, already moved by fromDistance. Only with a Blind end; with other ends such a surface gives
// a flat start at its middle, with a warning.
void extrudeStart(Feature& f, const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes,
                  const std::vector<RefAxis>& axes, const Part& part, double scale, std::vector<Issue>& issues, TopoDS_Shape& surface);
// Turns an extrude's end condition into the plain depth and start buildSketchSolid uses, for this point in the history.
// It counts from the start extrudeStart set. Up to surface (unless every surface is flat, parallel and level) and up to
// body make it long enough to cross the target and fill endTarget (meters, already moved by endOffset): the surfaces as a
// shell, or the body's solid, for the build to cut it back to.
// `wide`: the whole surface bodies the picked faces belong to, for a profile the picked faces don't cover.
// `flat`: the depth to a flat picked face's own level, when neither covers it; NaN without one.
// `extended`: the picked flat face carried on past its edges, for when neither covers the profile.
// `next`: with Up to next, the part it stops at.
struct EndTarget { TopoDS_Shape shape, wide, extended, next; double flat = std::nan(""); };
inline bool endMirrors(const Feature& f) {
    return f.kind == Kind::Extrude && f.mirrorEnd && (f.endType == Feature::EndReference || f.endType == Feature::EndUpToSurface || f.endType == Feature::EndUpToBody || f.endType == Feature::EndUpToNext);
}
// With endMirrored set, the depth and the target are the first side's, mirrored across the start.
void extrudeEnd(Feature& f, const Sketch& s, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale, std::vector<Issue>& issues, EndTarget* endTarget = nullptr);
// Works out a plane feature against the model as it is at that point in the history. False, with why, if it can't.
// axes: the axis features so far, for a plane through one of them; the X, Y and Z axes need none.
// part: for references to sketch points and lines (kSketchPointPrefix, kSketchCurvePrefix); without it they fail.
bool computePlane(Feature& f, const TopoDS_Shape& shape, const std::vector<FaceRec>& faces, const std::vector<RefPlane>& planes, double scale, RefPlane& out, std::string* why, const std::vector<RefAxis>* axes = nullptr, const Part* part = nullptr);
// Drops references nothing is attached to, except the ids in `keep`.
void skRemoveUnusedRefs(Sketch& s, const std::vector<int>& keep);
// Whether a curve of the sketch (not construction) ends where no other curve does: an open chain, as a sweep's path.
bool skHasOpenEnd(const Sketch& s);
bool skIsRef(const Sketch& s, int id); // a reference's point or curve, which only the model moves
std::string uniqueSketchId(Part& part); // never reuses one, or a stale expression could attach to the new sketch
std::string uniqueFeatureId(Part& part, const std::string& base);
// Everything that references a deleted feature is reported instead of silently changing.
void deleteFeature(Part& part, const std::string& id);

std::string edgeKey(const std::string& rootA, const std::string& rootB);
// What a rebuild left after each feature, so the next one can start after the last feature whose inputs (it and
// every feature before it, and the sketches they name) haven't changed. Only one build may use it at a time.
struct RebuildStep;
struct RebuildCache {
    std::vector<std::shared_ptr<RebuildStep>> steps;
    int reused = 0; // features taken from it by the last build
    std::string failedKey, failedError; // the last blend refused, so later edits don't try it again
    std::vector<Issue> failedIssues;
};
Build rebuild(const Part& part, RebuildCache* cache = nullptr);
// For tests only: patterns add their copies one boolean at a time, as before they were batched, to compare against.
extern bool g_patternsOneByOne;
// Held around every BRepMesh_IncrementalMesh: cached shapes share faces between builds, and meshing writes onto them.
std::mutex& kernelMeshLock();
// Runs fn and returns false if it died with a hardware fault, such as a null pointer inside the
// kernel. Normal C++ catch can't see those. Objects inside fn aren't destroyed in that case.
bool guardedCall(void (*fn)(void*), void* arg);
// Runs fn(0) to fn(n - 1) on every core, none depending on another. What one throws is thrown here once all are done, the
// first by number; false when a hardware fault stopped one. A single one runs as a plain call.
bool sideBySide(size_t n, const std::function<void(size_t)>& fn);
const Feature* findFeature(const Part& part, const std::string& id);
inline const Material* findMaterial(const Part& part, const std::string& name) { for (const Material& m : part.materials) if (m.name == name) return &m; return nullptr; }
// A face's material: the one set on the face, else its feature's, else Default.
inline const Material& faceMaterial(const Part& part, const std::string& root, const std::string& featureId) {
    auto it = part.faceMaterials.find(root);
    if (it != part.faceMaterials.end()) if (const Material* m = findMaterial(part, it->second)) return *m;
    const Feature* f = findFeature(part, featureId);
    const Material* m = f ? findMaterial(part, f->material) : nullptr;
    if (!m) m = findMaterial(part, part.defaultMaterial); // the part's own default, when it has one
    return m ? *m : defaultMaterial();
}
// Color variables (Part::colorVars). The key of a material's base color for colorLinks.
inline std::string materialColorKey(const std::string& name) { return "material:" + name; }
Part::ColorVar* findColorVar(Part& part, const std::string& name);
// Copies each variable's color onto what follows it, and drops links to variables that are gone. True if a material
// changed, so the caller can refresh them.
bool applyColorVars(Part& part);
// The color at a key (as colorLinks), RGBA packed as ImGui does, or 0 when it has none of its own; and setting it.
unsigned colorAt(const Part& part, const std::string& key);
void setColorAt(Part& part, const std::string& key, unsigned rgba);

// Project files store only the history and settings. Geometry is always rebuilt on load.
std::string serializeProject(const Part& part);
bool parseProject(const std::string& text, Part& out, std::string* error = nullptr);
bool saveProject(const Part& part, const std::string& path, std::string* error = nullptr);
bool loadProject(const std::string& path, Part& out, std::string* error = nullptr);

// --- Assemblies (assembly.cpp) ---
// A component as the assembly places it: its shape moved, its faces named "<component>/<root>", their materials.
struct PlacedComponent { TopoDS_Shape shape; std::vector<FaceRec> faces; std::map<std::string, Material> materials; std::array<double, 12> move{}; };
// Loads the first `count` features' components and solves their mates. False with `error` when a component can't be
// loaded or built; mates that can't be met are issues.
bool placeComponents(const Part& assembly, size_t count, std::map<std::string, PlacedComponent>& out, std::vector<Issue>& issues, std::string& error, Skeleton* skeleton = nullptr);
// A part edited in an assembly (Part::contextFile): the other components, in this part's frame, into b.context.
void buildContext(const Part& part, Build& b);
// Whether something is left out of the game mesh (Feature::bakeOnly), here or in a part this one takes from a file.
bool partLeavesOut(const Part& part);
// Whether a face, by its root, was made by a fillet or chamfer: here, in a copy a pattern made, or in a part from a file.
bool blendRoot(const Part& part, const std::string& root);
// A component's or context's file, as a full path: relative ones are taken from the part's folder.
std::string assemblyPath(const Part& part, const std::string& file);

// Configurations. The live variables of configuration `name` and the suppress flags, as that configuration.
Configuration captureConfiguration(const Part& part, const std::string& name);
// Keeps the live state as the active configuration, then makes `name` live: its own variables replace the old one's,
// the globals stay. False if there's none of that name.
bool switchConfiguration(Part& part, const std::string& name);
// A new configuration copied from the live state, its own variables included; it becomes the active one. The first
// call also names the state the part had until then "Default" (its variables stay global). Returns the name it got.
std::string addConfiguration(Part& part, const std::string& name);
// Renames a configuration, its variables following. False if the name is empty or taken.
bool renameConfiguration(Part& part, const std::string& from, const std::string& to);
// Deletes a configuration, switching away from it first. One left: the part's plain state again, its variables global.
bool deleteConfiguration(Part& part, const std::string& name);
// Whether `name` can be a new variable in `config` ("" for a global): not a global's, nor one of that configuration's;
// a global's must be no configuration's either.
bool variableNameFree(const Part& part, const std::string& name, const std::string& config);
// Every configuration's own variables, the active one's live ones included; `config` set on each.
std::vector<Variable> configVariables(const Part& part);
// The Variables window's own groups: collection ("global", "colors") and name.
bool addVariableGroup(Part& part, const std::string& collection, const std::string& name);

} // namespace anvil
