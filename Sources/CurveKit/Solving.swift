// CurveKit/Solving.swift
// Equations that a curve has to meet, and integrals.

import SIMDKit

enum Solver {
    /// Solves `below[i] x[i-1] + middle[i] x[i] + above[i] x[i+1] = right[i]`.
    static func threeRows(_ below: [Double], _ middle: [Double], _ above: [Double], _ right: [Place]) -> [Place] {
        let n = middle.count
        var c = above, x = right
        c[0] /= middle[0]; x[0] = x[0] / middle[0]
        for i in 1..<max(n, 1) {
            let k = 1 / (middle[i] - below[i] * c[i - 1])
            c[i] *= k; x[i] = (x[i] - x[i - 1] * below[i]) * k
        }
        for i in stride(from: n - 2, through: 0, by: -1) { x[i] -= x[i + 1] * c[i] }
        return x
    }
    /// The same where the last one is next to the first one (Sherman and Morrison). There are at least three.
    static func ring(_ below: [Double], _ middle: [Double], _ above: [Double], _ right: [Place]) -> [Place] {
        let n = middle.count, g = -middle[0], a = below[0], c = above[n - 1]
        var m = middle, u = [Place](repeating: .zero, count: n)
        m[0] -= g; m[n - 1] -= a * c / g
        u[0].x = g; u[n - 1].x = c
        let x = threeRows(below, m, above, right), z = threeRows(below, m, above, u), k = a / g
        let f = (x[0] + x[n - 1] * k) / (1 + z[0].x + z[n - 1].x * k)
        return x.indices.map { x[$0] - f * z[$0].x }
    }
}

/// Integrals over smooth functions (Gauss and Legendre, 16 places).
enum Gauss {
    /// Places from 0 to 1, and how much each counts.
    static let nodes: InlineArray<8, SIMD2<Double>> = {
        var all = InlineArray<8, SIMD2<Double>>(repeating: .zero)
        for i in 0..<8 {
            var x = Maths.sineAndCosine(.pi * (Double(i) + 0.75) / 16.5).cosine, slope = 0.0
            for _ in 0..<8 {
                var a = 1.0, b = x
                for k in 2...16 { (a, b) = (b, ((2 * Double(k) - 1) * x * b - (Double(k) - 1) * a) / Double(k)) }
                slope = 16 * (x * b - a) / (x * x - 1); x -= b / slope
            }
            all[i] = SIMD2(x, 1 / ((1 - x * x) * slope * slope))
        }
        return all
    }()
    @inline(__always) static func integral(_ a: Double, _ b: Double, _ f: (Double) -> Double) -> Double {
        let m = (a + b) / 2, h = (b - a) / 2
        var sum = 0.0
        let n = nodes
        for i in 0..<8 { sum += n[i].y * (f(m - h * n[i].x) + f(m + h * n[i].x)) }
        return sum * 2 * h
    }
    @inline(__always) static func integral(_ a: Double, _ b: Double, _ f: (Double) -> Place) -> Place {
        let m = (a + b) / 2, h = (b - a) / 2
        var sum = Place.zero
        let n = nodes
        for i in 0..<8 { sum += (f(m - h * n[i].x) + f(m + h * n[i].x)) * n[i].y }
        return sum * (2 * h)
    }
}

/// A curve that bends evenly more and more (a clothoid, or Euler's spiral), by its length.
struct Spiral {
    /// Where it begins, which way it goes there, how much it bends there, and how much more after a length of 1.
    var at: Place, heading: Double, bend: Double, more: Double, length: Double
    /// Places after equal lengths. From one to the next it turns so little that one integral is exact.
    private var steps: [Place] = [], step: Double
    init(at: Place, heading: Double, bend: Double, more: Double, length: Double) {
        self.at = at; self.heading = heading; self.bend = bend; self.more = more; self.length = length
        let most = max(bend.magnitude, (bend + more * length).magnitude) * length, n = max(Int((most / 1.5).rounded(.up)), 1)
        step = length / Double(n)
        var p = at
        for i in 0..<n { steps.append(p); p += way(step * Double(i), step * Double(i + 1)) }
    }
    func angle(_ s: Double) -> Double { heading + s * (bend + s * more / 2) }
    private func way(_ a: Double, _ b: Double) -> Place { Gauss.integral(a, b) { s in let (y, x) = Maths.sineAndCosine(angle(s)); return Place(x, y, 0, 0) } }
    func callAsFunction(_ s: Double) -> (Place, Place, Place) {
        let i = min(max(Int(s / step), 0), steps.count - 1), (y, x) = Maths.sineAndCosine(angle(s)), k = bend + s * more
        return (steps[i] + way(step * Double(i), s), Place(x, y, 0, 0), Place(-y * k, x * k, 0, 0))
    }
    /// How long the spiral is, and its bend at the ends, for a way of 1 from one end to the other.
    /// - Parameters: The angles from the first direction to the straight way, and from there to the last direction.
    static func between(_ a: Double, _ b: Double) -> (length: Double, bend: Double, end: Double) {
        // With a length of 1, the direction is k s + m s² / 2 from the middle. What has to be found is m (Raph Levien).
        let k = a + b, x = k / 2 / .pi
        func ends(_ m: Double) -> (angle: Double, way: Double) {
            // Turns of more than one radian or so are done in parts.
            let n = max(Int(((k.magnitude + m.magnitude / 2) / 1.5).rounded(.up)), 1), h = 1 / Double(n)
            var p = Place.zero
            for i in 0..<n { p += Gauss.integral(-0.5 + h * Double(i), -0.5 + h * Double(i + 1)) { s in let (y, x) = Maths.sineAndCosine(s * (k + s * m / 2)); return Place(x, y, 0, 0) } }
            return (Maths.angle(y: p.y, x: p.x), p.length)
        }
        func error(_ m: Double) -> (Double, Double) { let e = ends(m); return (b - a - (m / 4 - 2 * e.angle), e.way) }
        var old = 0.0, was = b - a, m = 6 * (1 - x * x * x.magnitude) * (b - a), way = 1.0
        for _ in 0..<20 {
            let (e, w) = error(m)
            way = w
            if e.magnitude < 1e-13 || e == was { break }
            let next = m + (old - m) * e / (e - was)
            (old, was, m) = (m, e, next)
        }
        way = max(way, 1e-9)
        return (1 / way, (k - m / 2) * way, (k + m / 2) * way)
    }
}
