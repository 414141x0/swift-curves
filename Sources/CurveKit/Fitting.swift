// CurveKit/Fitting.swift
// Few spans for many points.

import SIMDKit

extension Curve {
    /// The cubic curve with few spans that is nowhere farther from points than a tolerance: for lines drawn by hand, and tracks.
    ///
    /// Its direction doesn't jump, except at points where the line turns by more than `corner`.
    /// - Parameter corner: In radians.
    public init(fitting points: [Point], tolerance: Double, corner: Double = 1) {
        var p: [Place] = []
        for q in points.map({ $0.all }) where q != p.last { p.append(q) }
        precondition(!p.isEmpty, "A curve needs a point")
        if p.count < 3 { self.init(lines: p.map { Point($0) }); return }
        var out: [Place] = []
        /// The direction of a line through the points near one, seen from there to the end of the part.
        func way(_ i: Int, _ by: Int, _ end: Int) -> Place {
            var sum = Place.zero, n = 0, k = i + by
            while n < 3, by > 0 ? k <= end : k >= end { sum += (p[k] - p[i]).unit / Double(n + 1); n += 1; k += by }
            return sum.unit
        }
        func fit(_ a: Int, _ b: Int, _ from: Place, _ to: Place, _ depth: Int) {
            let n = b - a
            func add(_ c: [Place]) { out += c.map { var q = $0; q.w = 1; return q } }
            let chord = (p[b] - p[a]).length / 3
            if n == 1 { add([p[a], p[a] + from * chord, p[b] + to * chord, p[b]]); return }
            // How far along each point is, first by the length of the line.
            var u = [0.0]
            for i in a + 1...b { u.append(u[i - a - 1] + (p[i] - p[i - 1]).length) }
            let l = u[n]
            for i in u.indices { u[i] /= l }
            var c = [p[a], p[a], p[b], p[b]], worst = (at: a + n / 2, far: Double.infinity)
            for round in 0..<8 {
                // The two lengths of the arms that make the squares of all distances smallest.
                var xx = 0.0, xy = 0.0, yy = 0.0, x = 0.0, y = 0.0
                for i in 0...n {
                    let t = u[i], v = 1 - t, b0 = v * v * v, b1 = 3 * t * v * v, b2 = 3 * t * t * v, b3 = t * t * t
                    let f = from * b1, g = to * b2, r = p[a + i] - p[a] * (b0 + b1) - p[b] * (b2 + b3)
                    xx += f.dot(f); xy += f.dot(g); yy += g.dot(g); x += f.dot(r); y += g.dot(r)
                }
                let d = xx * yy - xy * xy
                var s = d.magnitude > 1e-12 * xx * yy ? (x * yy - y * xy) / d : 0, e = d.magnitude > 1e-12 * xx * yy ? (y * xx - x * xy) / d : 0
                if s < chord * 0.01 || e < chord * 0.01 || s > 9 * l || e > 9 * l { s = chord; e = chord }
                c = [p[a], p[a] + from * s, p[b] + to * e, p[b]]
                worst = (a + n / 2, 0)
                let one = Spans(order: 4, points: c, breaks: [0, 1])
                for i in 1..<n {
                    var k = one.derivatives(0, u[i])
                    // Each point belongs to the place that is nearest to it (one step of Newton's method).
                    let o = k.0 - p[a + i], z = k.1.squared + o.dot(k.2)
                    if z > 0 { u[i] = min(max(u[i] - o.dot(k.1) / z, 0), 1); k.0 = one.place(0, u[i]) }
                    let far = (k.0 - p[a + i]).xyz.length
                    if far > worst.far { worst = (a + i, far) }
                }
                if worst.far <= tolerance { add(c); return }
                if worst.far > tolerance * 16, round > 1 { break }
            }
            let m = depth > 0 ? min(max(worst.at, a + 1), b - 1) : (a + b) / 2, d = (p[min(m + 1, b)] - p[max(m - 1, a)]).unit
            let w = d == .zero ? (p[m] - p[a]).unit : d
            fit(a, m, from, -w, depth - 1); fit(m, b, w, to, depth - 1)
        }
        let limit = Maths.sineAndCosine(min(max(corner, 0), .pi)).cosine
        var start = 0
        for i in 1..<p.count {
            // A corner: seen from there, the line goes away in directions that aren't opposite.
            if i < p.count - 1, -way(i, -1, start).dot(way(i, 1, p.count - 1)) >= limit { continue }
            fit(start, i, way(start, 1, i), way(i, -1, start), 40)
            start = i
        }
        self.init(Spans(order: 4, points: out, breaks: (0...out.count / 4).map(Double.init), isClosed: false))
    }
}
