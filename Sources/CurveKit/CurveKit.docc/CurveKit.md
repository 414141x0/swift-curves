# ``CurveKit``

Curves in a plane and in space, and surfaces made of them.

## Overview

Make a ``Curve`` through points, with a ``CurveStyle`` that says how it gets from one to the next, or pulled by points, or from a rule. All of them are kept as Bézier spans, so all of them can do the same, equally fast.

```swift
let curve = Curve(through: points, .spiral)
let nearest = curve.nearest(to: finger)
```

A curve answers one question at a time with double precision. For drawing, a ``CurveSampler`` works out eight places at once, and `CurveKitGPU` as many as you like. To go along a curve with even speed, keep what ``Curve/measured(tolerance:)`` returns, and ask it for the parameter after a length. ``Travel`` says how far something has come that has to speed up and slow down.

## Topics

### Curves
- ``Curve``
- ``CurveStyle``
- ``CurvePoint``

### Going along
- ``CurveLength``
- ``Travel``
- ``CurveFrame``

### Many places
- ``CurveSampler``

### Surfaces
- ``Surface``
