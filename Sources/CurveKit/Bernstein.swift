// CurveKit/Bernstein.swift
// Polynomials from 0 to 1, by their control values. They are never larger than the largest one, nor smaller than the smallest.

import SIMDKit

struct Bernstein {
    var c: [Double]
    init(_ c: [Double]) { self.c = c }
    var degree: Int { c.count - 1 }

    func callAsFunction(_ u: Double) -> Double {
        var w = c
        for r in 1..<max(c.count, 1) { for k in 0..<c.count - r { w[k] += (w[k + 1] - w[k]) * u } }
        return w[0]
    }
    var slope: Bernstein { c.count < 2 ? Bernstein([0]) : Bernstein((0..<degree).map { (c[$0 + 1] - c[$0]) * Double(degree) }) }
    /// How many ways there are to choose `k` of `n`.
    static func choose(_ n: Int, _ k: Int) -> Double { var r = 1.0; for i in 0..<min(k, n - k) { r = (r * Double(n - i) / Double(i + 1)).rounded() }; return r }

    static func * (a: Bernstein, b: Bernstein) -> Bernstein {
        let m = a.degree, n = b.degree
        var r = [Double](repeating: 0, count: m + n + 1)
        for i in 0...m { for k in 0...n { r[i + k] += a.c[i] * b.c[k] * choose(m, i) * choose(n, k) } }
        for i in r.indices { r[i] /= choose(m + n, i) }
        return Bernstein(r)
    }
    static func + (a: Bernstein, b: Bernstein) -> Bernstein { let (x, y) = level(a, b); return Bernstein(zip(x, y).map { $0 + $1 }) }
    static func - (a: Bernstein, b: Bernstein) -> Bernstein { let (x, y) = level(a, b); return Bernstein(zip(x, y).map { $0 - $1 }) }
    private static func level(_ a: Bernstein, _ b: Bernstein) -> ([Double], [Double]) {
        func up(_ c: [Double], _ n: Int) -> [Double] {
            var c = c
            while c.count < n { let m = Double(c.count); c = (0...c.count).map { k in (k > 0 ? c[k - 1] * Double(k) / m : 0) + (k < c.count ? c[k] * (1 - Double(k) / m) : 0) } }
            return c
        }
        let n = max(a.c.count, b.c.count)
        return (up(a.c, n), up(b.c, n))
    }

    /// Where it is zero, in order. A place where it only touches zero may be left out.
    var roots: [Double] {
        let size = c.reduce(0) { max($0, $1.magnitude) }
        if size == 0 || c.count < 2 { return [] }
        var found: [Double] = []
        // Its sign changes at most as often as that of its control values.
        var stack: [(c: [Double], a: Double, b: Double)] = [(c.map { $0.magnitude < size * 1e-15 ? 0 : $0 }, 0, 1)]
        while let (c, a, b) = stack.popLast() {
            var changes = 0, last = 0.0
            for v in c where v != 0 { if last * v < 0 { changes += 1 }; last = v }
            let first = c[0], end = c[c.count - 1]
            if first == 0, found.last.map({ a - $0 > 1e-12 }) ?? true { found.append(a) }
            if changes == 0 { if end == 0, b == 1, found.last.map({ 1 - $0 > 1e-12 }) ?? true { found.append(1) }; continue }
            if changes == 1, first * end < 0 {
                // One root. Newton's method, kept between two places on either side of it.
                let whole = Bernstein(c), slope = whole.slope
                var low = 0.0, high = 1.0, t = first / (first - end)
                for _ in 0..<80 {
                    let f = whole(t)
                    if f == 0 { break }
                    if (f < 0) == (first < 0) { low = t } else { high = t }
                    let s = slope(t); var next = s != 0 ? t - f / s : -1
                    if !(next > low && next < high) { next = (low + high) / 2 }
                    let step = (next - t).magnitude; t = next
                    if step < 1e-16 { break }
                }
                found.append(a + (b - a) * t); continue
            }
            if b - a < 1e-13 { found.append((a + b) / 2); continue }
            let m = (a + b) / 2
            var left = c, right = c, w = c
            let n = c.count
            for r in 0..<n { left[r] = w[0]; right[n - 1 - r] = w[n - 1 - r]; for k in 0..<max(n - 1 - r, 0) { w[k] = (w[k] + w[k + 1]) / 2 } }
            stack.append((right, m, b)); stack.append((left, a, m))
        }
        return found
    }
}

extension Spans {
    /// One axis of a span as a polynomial: 0 for x, and 3 for the weights.
    func axis(_ i: Int, _ k: Int) -> Bernstein { Bernstein((0..<order).map { points[i * order + $0][k] }) }
    /// The direction of a span on one axis, times the weight twice.
    func slope(_ i: Int, _ k: Int) -> Bernstein {
        let a = axis(i, k)
        if !hasWeights { return a.slope }
        let w = axis(i, 3)
        return a.slope * w - a * w.slope
    }
}
