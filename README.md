# swift-curves

Curves and surfaces in memory-safe Swift: thirteen ways to make them, one way to work with them, eight places at a time on the processor and millions on the GPU. It works in Embedded Swift, and stands on [swift-simd](https://github.com/414141x0/swift-simd) only, and for the GPU on [swift-gpu](https://github.com/414141x0/swift-gpu).

![The same points with eight styles, and how much each curve bends](Docs/Styles.png)

```swift
import CurveKit

let curve = Curve(through: points, .spiral)              // SIMD2 or SIMD3, of Float or Double
curve[1.5]                                               // half of the way from the second to the third point
curve.sample(at: 1.5)                                    // with three derivatives
curve.nearest(to: finger).point
curve.svg()

let way = curve.measured()
let ride = Travel(distance: way.length, speed: 200, acceleration: 800, jerk: 5000)
curve[way.parameter(at: ride[time])]                     // begins and ends at rest, without a jolt
```

| Make one | |
|---|---|
| Through points | `.straight`, `.monotone` for charts, `.catmullRom`, `.smooth` (C²), `.smoother` (C⁴), `.local` (C², only four spans change), `.spiral` (clothoids, G²), `.hobby`, `.kappa` (bends most at the points) |
| Pulled by points | Bézier curves up to a degree of 31, with weights too; B-splines and NURBS, open or closed, with your own knots |
| From rules | circles and ellipses, exactly; Euler's spiral; polynomials; velocities at points (Hermite); any function, to a tolerance |
| From others | parts, joints, the way back, `offset(by:)`, `cubic(tolerance:)`, `evenly()`, `mapped`, SVG paths with exact arcs, and `Curve(fitting:tolerance:)` for lines drawn by hand |

| Ask it | |
|---|---|
| At a place | derivatives, tangent, normal, curvature, torsion, frames that don't twist |
| As a whole | length, the place after a length, the nearest place, box, area, windings, extrema, inflections, where it meets others and itself |
| Many places | evenly spread, evenly spaced, as few lines as a tolerance allows, or millions with `CurveSampler` and `CurveEvaluator` |

`Surface` is made of curves: pulled by or going through a grid of points, over ribs, between two curves, turned around an axis, or an outline moved along a path. It gives normals and meshes.

## One kind of curve

Whatever a curve is made from, it is kept as Bézier spans, one after another. So there is one way to evaluate it, one to measure it and one to put it onto a GPU, and each only had to be made fast once. What isn't a polynomial, such as a spiral, becomes spans of degree 5 that are nowhere farther from it than a tolerance.

## Which style

- For **drawing**, `.spiral`. Its bend changes evenly, which is what calm lines have in common. `.hobby` looks nearly the same, costs a hundredth, and has one cubic span for each point.
- For **pulling at points with the hand**, `.kappa`: what is pulled is always a tip.
- For **charts**, `.monotone`: it doesn't claim peaks that nobody has measured.
- For **movements**, `.smooth`, and `.smoother` where also the jerk mustn't jump.
- For **long curves that are edited**, `.catmullRom` or `.local`: only what is near changes.

## How fast it is

One core of an M4 Pro. The curve is a cubic one with 99 spans.

| | |
|---|---|
| A million places, evenly spread | 0.44 ms |
| …anywhere | 2.1 ms |
| …of a NURBS curve, evenly spread / anywhere | 0.63 / 5.4 ms |
| …with their derivatives, on the GPU, with the trip there and back | 0.26 ms |
| The nearest place of all 99 spans | 7 µs |
| Its length, to 11 digits | 0.27 ms |
| Through 100 points, `.smooth` / `.hobby` / `.spiral` | 10 / 14 / 3800 µs |

## How right it is

Tests compare styles, NURBS and lengths with other implementations, and everything else with what follows from its definition: points of a circle make a circle, a curve beside another one is as far away everywhere, and the nearest place is nearer than 20,000 others. `Tools/audit.sh` compiles all of it as Embedded Swift with strict memory safety, and looks for unsafe code.

## What is missing

Trimmed surfaces and solids, where surfaces meet, and the nearest place of a surface. Offsets don't take out the loops where a curve bends more than the distance allows.

```swift
.package(url: "https://github.com/414141x0/swift-curves.git", .upToNextMinor(from: "0.3.0"))
```

MIT.
