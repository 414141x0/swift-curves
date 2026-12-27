import Foundation
import GPU
import GPUMetal
import Testing
@testable import CurveKit
import CurveKitGPU

typealias P = SIMD2<Double>
typealias Q = SIMD3<Double>
func far(_ a: P, _ b: P) -> Double { let d = a - b; return (d * d).sum().squareRoot() }
func far(_ a: Q, _ b: Q) -> Double { let d = a - b; return (d * d).sum().squareRoot() }
func rows(_ name: String) throws -> [[Substring]] {
    let url = try #require(Bundle.module.url(forResource: "Files/" + name, withExtension: "txt"))
    return try String(contentsOf: url, encoding: .utf8).split(separator: "\n").map { $0.split(separator: " ") }
}
struct Dice { var s: UInt64 = 7; mutating func next(_ r: ClosedRange<Double> = -5...5) -> Double { s = s &* 6364136223846793005 &+ 1442695040888963407; return r.lowerBound + (r.upperBound - r.lowerBound) * Double(s >> 11) / 9007199254740992 } }
let dots: [P] = [P(0, 0), P(3, 4), P(7, 5), P(9, 1), P(14, 2), P(15, 8), P(8, 11)]
let styles: [CurveStyle] = [.straight, .monotone, .catmullRom, .smooth, .smooth(alpha: 0), .smoother, .local, .spiral, .spiral(curl: 1), .hobby, .hobby(tension: 1.4, curl: 0.5), .kappa]

@Suite struct Making {
    @Test func `Bézier curves are what de Casteljau says`() {
        var dice = Dice()
        for n in 2...20 {
            let p = (0..<n).map { _ in Q(dice.next(), dice.next(), dice.next()) }, c = Curve(bezier: p)
            for t in [0, 0.1, 0.37, 0.5, 0.92, 1] {
                var w = p
                for r in 1..<n { for k in 0..<n - r { w[k] = w[k] * (1 - t) + w[k + 1] * t } }
                #expect(far(c[t], w[0]) < 1e-13 * 50)
                let e = 1e-5, s = c.sample(at: t), a = c.sample(at: max(t - e, 0)), b = c.sample(at: min(t + e, 1)), h = min(t + e, 1) - max(t - e, 0)
                if t > 0, t < 1 {
                    #expect(far((b.point - a.point) / h, s.velocity) < 1e-4 * Double(n * n * n) && far((b.velocity - a.velocity) / h, s.acceleration) < 1e-4 * Double(n * n * n * n))
                    #expect(far((b.acceleration - a.acceleration) / h, s.jerk) < 1e-4 * Double(n * n * n * n * n))
                }
            }
            #expect(c[0] == p[0] && c[1] == p[n - 1])
        }
    }
    @Test func `styles are those of others`() throws {
        var points: [P] = []
        for r in try rows("styles") {
            let v = r.dropFirst(4).compactMap { Double($0) }, p = stride(from: 0, to: v.count, by: 2).map { P(v[$0], v[$0 + 1]) }
            if r[0] == "points" { points = p; continue }
            let isClosed = r[2] == "1", style: CurveStyle = switch r[0] { case "smooth": .smooth(alpha: 0); case "hobby": .hobby; case "smoother": .smoother(alpha: 0); default: .kappa }
            let c = Curve(through: points, style, isClosed: isClosed)
            if r[0] == "smoother" { for q in stride(from: 0, to: p.count, by: 3) { #expect(c.nearest(to: p[q]).distance < 2e-8) }; continue }
            let d = Int(r[3]) ?? 0
            #expect(c.degree == d && c.count == (p.count - 1) / d)
            for i in 0..<c.count { for (k, q) in c.span(i).points.enumerated() { #expect(far(q, p[i * d + k]) < (r[0] == "kappa" ? 1e-3 : 1e-9), "\(r[0]) \(isClosed) \(i) \(k)") } }
        }
    }
    @Test func `NURBS and spirals are those of others`() throws {
        let c = Curve(pulledBy: [P(0, 0), P(1, 3), P(4, 4), P(6, 0), P(9, 1), P(10, 5)], knots: [0, 0, 0, 0, 1, 2.5, 4, 4, 4, 4], weights: [1, 2, 0.5, 3, 1, 1])
        let s = Curve<P>.spiral(from: P(1, 2), heading: 0.3, curvature: (-0.2, 1.5), length: 9, tolerance: 1e-9)
        for r in try rows("places") {
            let v = r.dropFirst().compactMap { Double($0) }
            switch r[0] {
            case "nurbs": let q = c.sample(at: v[0]); #expect(far(q.point, P(v[1], v[2])) < 1e-12 && far(q.velocity, P(v[3], v[4])) < 1e-11 && far(q.acceleration, P(v[5], v[6])) < 1e-9)
            case "length": #expect(abs(c.length - v[0]) < 1e-10)
            case "near": let n = c.nearest(to: P(v[0], v[1])); #expect(abs(n.distance - v[3]) < 1e-9 && abs(n.parameter - v[2]) < 1e-6)
            default: #expect(far(s[v[0]], P(v[1], v[2])) < 2e-9)
            }
        }
        #expect(abs(s.length - 9) < 1e-8)
    }
    @Test(arguments: [false, true]) func `every style goes through its points without a jump`(_ isClosed: Bool) {
        for (n, style) in styles.enumerated() {
            let c = Curve(through: dots, style, isClosed: isClosed), smooth = [0, 1, 1, 2, 2, 4, 2, 2, 2, 1, 1, 1][n]
            #expect(c.isClosed == isClosed)
            if style != .kappa { for (i, p) in dots.enumerated() { #expect(far(c[Double(i)], p) < 1e-9, "\(n) \(i)") } } else { for p in dots { #expect(c.nearest(to: p).distance < 1e-9) } }
            for i in 1..<(isClosed ? c.count + 1 : c.count) {
                let j = i % c.count, a = c.spans.derivatives(i - 1, 1), b = c.spans.derivatives(j, 0)
                #expect((a.0 - b.0).length < 1e-9)
                if smooth > 0 { #expect((a.1.unit - b.1.unit).length < 1e-6, "\(n) \(i)") }
                // How much it bends doesn't jump either.
                func bend(_ d: (Place, Place, Place, Place)) -> Double { d.1.turn(d.2) / (d.1.length * d.1.squared) }
                // Those of `kappa` go to the other side at once where a line turns the other way.
                if smooth > 1 || style == .kappa { #expect(abs(abs(bend(a)) - abs(bend(b))) < 2e-5, "\(n) \(i) \(bend(a)) \(bend(b))") }
            }
        }
    }
    @Test func `points of a circle make a circle`() {
        let p = (0..<5).map { P(cos(Double($0) * 1.2), sin(Double($0) * 1.2)) }
        for c in [Curve(through: p, .spiral(curl: 1)), Curve(through: (0..<7).map { P(cos(Double($0) * 2 * .pi / 7), sin(Double($0) * 2 * .pi / 7)) }, .spiral, isClosed: true), Curve(around: .zero, axes: (P(1, 0), P(0, 1)))] {
            for q in c.points(count: 300) { #expect(abs(far(q, .zero) - 1) < 2e-6) }
        }
        let e = Curve(around: Q(1, 2, 3), axes: (Q(2, 0, 0), Q(0, 0, 1)), from: 0.4, to: 5)
        #expect(e.isClosed == false && far(e[0], Q(1 + 2 * cos(0.4), 2, 3 + sin(0.4))) < 1e-14 && far(e[4.6], Q(1 + 2 * cos(5), 2, 3 + sin(5))) < 1e-14)
    }
    @Test func `charts don't go beyond what was measured`() {
        var dice = Dice(s: 5)
        for _ in 0..<50 {
            var x = 0.0
            let p = (0..<12).map { _ in x += dice.next(0.1...3); return P(x, dice.next()) }, c = Curve(through: p, .monotone)
            for i in 0..<11 { for q in c[Double(i)...Double(i + 1)].points(count: 40) { #expect(q.y >= min(p[i].y, p[i + 1].y) - 1e-12 && q.y <= max(p[i].y, p[i + 1].y) + 1e-12 && q.x >= p[i].x - 1e-12) } }
        }
    }
    @Test func `odd input is taken`() {
        for style in styles {
            #expect(Curve(through: [P(1, 2)], style)[0.5] == P(1, 2))
            #expect(far(Curve(through: [P(1, 2), P(3, 4)], style, isClosed: true)[0.5], P(2, 3)) < 1e-12)
            for closed in [false, true] {
                let a = Curve(through: [P(0, 0), P(1, 0), P(1, 0), P(2, 0), P(0, 0)], style, isClosed: closed), b = Curve(through: [P(0, 0), P(1, 1), P(0, 0), P(1, 1.0001)], style, isClosed: closed)
                for t in [0, 0.5, 1.5, 2.9] { #expect(a[t].x.isFinite && a[t].y.isFinite && b[t].x.isFinite && b[t].y.isFinite, "\(style)") }
            }
        }
        let poly = Curve(polynomial: [P(1, 0), P(2, 1), P(0, -3), P(1, 1)], over: -1...3)
        for t in [-1, 0, 1.3, 3] { #expect(far(poly[t], P(1 + 2 * t + t * t * t, t - 3 * t * t + t * t * t)) < 1e-12) }
        let sine = Curve<P>(over: 0...6, tolerance: 1e-8) { (P($0, sin($0)), P(1, cos($0)), P(0, -sin($0))) }
        for i in 0...600 { let t = Double(i) / 100; #expect(far(sine[t], P(t, sin(t))) < 1e-8) }
        let h = Curve(through: [P(0, 0), P(1, 1)], velocities: [P(1, 0), P(0, 3)], times: [2, 4])
        #expect(h[2] == P(0, 0) && far(h.sample(at: 4).velocity, P(0, 3)) < 1e-14 && far(h.sample(at: 2).velocity, P(1, 0)) < 1e-14)
    }
}

@Suite struct Measuring {
    let c = Curve(through: dots, .smooth)
    @Test func `lengths, and places after a length`() {
        let p = c.points(count: 200_001), sum = zip(p, p.dropFirst()).reduce(0) { $0 + far($1.0, $1.1) }
        #expect(abs(c.length - sum) < 1e-6)
        let way = c.measured(tolerance: 1e-8)
        #expect(abs(way.length - c.length) < 1e-9)
        for i in 0...50 {
            let l = way.length * Double(i) / 50, t = way.parameter(at: l)
            #expect(abs(c[0...max(t, 0)].length - l) < 1e-7 && abs(way.length(to: t) - l) < 1e-7)
        }
        let even = c.evenly(tolerance: 1e-6)
        for i in 1..<40 { let s = even.sample(at: way.length * Double(i) / 40); #expect(abs(far(s.velocity, .zero) - 1) < 1e-3 && far(s.point, c[way.parameter(at: way.length * Double(i) / 40)]) < 2e-6) }
        let q = c.points(spacing: 0.5), gaps = zip(q, q.dropFirst()).map { far($0, $1) }
        #expect(abs((gaps.max() ?? 0) - (gaps.min() ?? 0)) < 0.02)
        let stop = Curve(bezier: [P(0, 0), P(0, 0), P(1, 0), P(1, 0)]); #expect(abs(stop.length - 1) < 1e-10 && abs(stop.measured().parameter(at: 0.5) - 0.5) < 1e-6)
    }
    @Test func `the nearest place is the nearest`() {
        var dice = Dice(s: 3)
        for style in [CurveStyle.smooth, .kappa, .spiral, .straight] {
            let c = Curve(through: dots, style, isClosed: true), all = c.points(count: 20_001)
            for _ in 0..<40 {
                let p = P(dice.next(-3...18), dice.next(-3...14)), n = c.nearest(to: p), d = all.reduce(100) { min($0, far($1, p)) }
                #expect(n.distance <= d + 1e-12 && n.distance > d - 1e-2 && far(c[n.parameter], n.point) < 1e-12 && abs(far(n.point, p) - n.distance) < 1e-12)
            }
        }
        let round = Curve(around: P(1, 1), axes: (P(3, 0), P(0, 3)))
        #expect(abs(round.nearest(to: P(1, 1)).distance - 3) < 1e-12 && far(round.nearest(to: P(10, 1)).point, P(4, 1)) < 1e-9)
    }
    @Test func `boxes, area, windings and inflections`() {
        for c in [c, Curve(through: dots, .hobby, isClosed: true), Curve(around: P(4, 5), axes: (P(3, 1), P(-1, 2)))] {
            let b = c.boundingBox, all = c.points(count: 100_001)
            let low = P(all.map(\.x).min()!, all.map(\.y).min()!), high = P(all.map(\.x).max()!, all.map(\.y).max()!)
            #expect(far(b.low, low) < 1e-6 && far(b.high, high) < 1e-6 && all.allSatisfy { $0.x >= b.low.x - 1e-12 && $0.y >= b.low.y - 1e-12 && $0.x <= b.high.x + 1e-12 && $0.y <= b.high.y + 1e-12 })
            let area = zip(all, all.dropFirst() + [all[0]]).reduce(0) { $0 + $1.0.x * $1.1.y - $1.0.y * $1.1.x } / 2
            #expect(abs(c.area - area) < 1e-5)
            var dice = Dice(s: 9)
            for _ in 0..<60 {
                let p = P(dice.next(-3...18), dice.next(-3...14))
                var angle = 0.0
                for (a, b) in zip(all, all.dropFirst() + [all[0]]) { let x = a - p, y = b - p; angle += atan2(x.x * y.y - x.y * y.x, x.x * y.x + x.y * y.y) }
                #expect(c.windings(around: p) == Int((angle / 2 / .pi).rounded()))
            }
        }
        #expect(abs(Curve(around: .zero, axes: (P(2, 0), P(0, 1))).area - 2 * .pi) < 1e-12)
        let s = Curve(polynomial: [P(0, 0), P(1, 0), P(0, 0), P(0, 1)], over: -1...2)
        #expect(s.inflections.count == 1 && abs(s.inflections[0]) < 1e-12 && s.extrema(on: 0).isEmpty)
        let k = Curve(around: .zero, axes: (Q(2, 0, 0), Q(0, 2, 0))); #expect(abs(k.curvature(at: 1) - 0.5) < 1e-12 && abs(k.torsion(at: 1)) < 1e-12)
        let helix = Curve<Q>(over: 0...6, tolerance: 1e-9) { (Q(cos($0), sin($0), $0), Q(-sin($0), cos($0), 1), Q(-cos($0), -sin($0), 0)) }
        #expect(abs(helix.curvature(at: 3) - 0.5) < 1e-5 && abs(helix.torsion(at: 3) - 0.5) < 1e-3)
    }
    @Test func `where curves meet`() {
        let a = Curve(around: P(0, 0), axes: (P(2, 0), P(0, 2))), b = Curve(around: P(1, 0), axes: (P(2, 0), P(0, 2)))
        let m = a.intersections(with: b)
        #expect(m.count == 2 && m.allSatisfy { far(a[$0.0], b[$0.1]) < 1e-9 && abs(a[$0.0].x - 0.5) < 1e-9 })
        // Two cubics can meet nine times.
        let x = Curve(bezier: [P(0, 0), P(1, 15), P(2, -14), P(3, 1)]), y = Curve(bezier: [P(-1, 0.2), P(10, 1.3), P(-8, -0.6), P(4, 0.8)])
        for (s, t) in x.intersections(with: y) { #expect(far(x[s], y[t]) < 1e-8) }
        let p = x.points(count: 4001), q = y.points(count: 4001)
        var crossings = 0
        for i in 0..<4000 { for k in 0..<4000 {
            let a = p[i], b = p[i + 1], c = q[k], d = q[k + 1]
            if max(a.x, b.x) < min(c.x, d.x) || max(c.x, d.x) < min(a.x, b.x) || max(a.y, b.y) < min(c.y, d.y) || max(c.y, d.y) < min(a.y, b.y) { continue }
            func side(_ a: P, _ b: P, _ c: P) -> Bool { (b.x - a.x) * (c.y - a.y) > (b.y - a.y) * (c.x - a.x) }
            if side(a, b, c) != side(a, b, d), side(c, d, a) != side(c, d, b) { crossings += 1 }
        } }
        #expect(x.intersections(with: y).count == crossings && crossings > 4)
        let loop = Curve(bezier: [P(0, 0), P(4, 3), P(-2, 3), P(2, 0)]), s = loop.selfIntersections()
        #expect(s.count == 1 && far(loop[s[0].0], loop[s[0].1]) < 1e-9)
        #expect(Curve(through: dots, .smooth, isClosed: true).selfIntersections().isEmpty)
    }
}

@Suite struct Changing {
    @Test func `parts, and the way back`() {
        for c in [Curve(through: dots, .smoother), Curve(around: P(1, 1), axes: (P(3, 0), P(0, 2))), Curve(through: dots, .kappa, isClosed: true)] {
            let e = c.range.upperBound, part = c[0.3...e - 0.4], (a, b) = c.split(at: 1.2), r = c.reversed(), up = c.raised(toDegree: 7), joined = a.appending(b)
            for i in 0...20 {
                let t = 0.3 + (e - 0.7) * Double(i) / 20
                #expect(far(part[t], c[t]) < 1e-12 && far(t < 1.2 ? a[t] : b[t], c[t]) < 1e-12 && far(r[e - t], c[t]) < 1e-12 && far(up[t], c[t]) < 1e-12 && far(joined[t], c[t]) < 1e-12)
            }
            #expect(part.range == 0.3...e - 0.4)
            let cubic = c.cubic(tolerance: 1e-5)
            #expect(cubic.degree == 3 && !cubic.hasWeights)
            for q in cubic.points(count: 99) { #expect(c.nearest(to: q).distance < 1e-5) }
        }
        let ring = Curve(through: dots, .smooth, isClosed: true), over = ring[5...9]
        for t in [5, 6.5, 7, 8.2, 9] { #expect(far(over[t], ring[t]) < 1e-12) }
        #expect(far(ring[-0.5], ring[6.5]) < 1e-12)
        let turned = ring.mapped(x: P(0, 2), y: P(-1, 0), offset: P(5, 5)); #expect(far(turned[2.5], P(5 - ring[2.5].y, 5 + 2 * ring[2.5].x)) < 1e-12)
    }
    @Test func `beside a curve is always as far away`() {
        let c = Curve(through: dots, .spiral, isClosed: true)
        for d in [-0.7, 0.4] { let o = c.offset(by: d); for p in o.points(count: 200) { #expect(abs(c.nearest(to: p).distance - abs(d)) < 1e-4) } }
        let o = Curve(around: .zero, axes: (P(2, 0), P(0, 2))).offset(by: 0.5)
        for p in o.points(count: 50) { #expect(abs(far(p, .zero) - 1.5) < 1e-6) }
    }
    @Test func `lines are near enough, and few`() {
        for c in [Curve(through: dots, .smooth), Curve(around: P(1, 1), axes: (P(30, 0), P(0, 20))), Curve(through: dots, .smoother, isClosed: true)] {
            for e in [0.1, 0.001] {
                let p = c.flattened(tolerance: e), l = Curve(lines: p)
                for q in c.points(count: 400) { #expect(l.nearest(to: q).distance <= e) }
                #expect(p.count < Int(6 * c.length / e.squareRoot() / 3))
            }
        }
    }
    @Test func `few spans for many points`() {
        let c = Curve(through: dots, .smooth), p = c.points(count: 500)
        for e in [0.2, 0.01, 0.0001] {
            let f = Curve(fitting: p, tolerance: e)
            for q in p { #expect(f.nearest(to: q).distance <= e) }
            #expect(f.count <= (e > 0.1 ? 9 : e > 0.001 ? 20 : 60), "\(e) \(f.count)")
        }
        // Corners stay.
        let box = Curve(lines: [P(0, 0), P(5, 0), P(5, 5), P(0, 5)], isClosed: true), b = Curve(fitting: box.points(count: 401), tolerance: 0.001)
        #expect(b.count == 4 && far(b[1], P(5, 0)) < 1e-9)
        #expect(Curve(fitting: [P(1, 1), P(1, 1)], tolerance: 1)[0] == P(1, 1))
    }
    @Test func `SVG paths go both ways`() throws {
        let c = Curve(through: dots, .hobby, isClosed: true), d = c.svg(digits: 6), r = try #require(Curve<P>.curves(svg: d))
        #expect(r.count == 1 && r[0].isClosed && d.hasPrefix("M0 0 C") && d.hasSuffix(" Z"))
        for t in [0, 1.7, 5.5] { #expect(far(r[0][t], c[t]) < 1e-5) }
        let a = try #require(Curve<P>.curves(svg: "M10-20h5v5l-1 1zm1,1 2 2 3e0.5T9 9M0 0A5 5 0 1 0 6 8a3 2 30 01.5.25"))
        #expect(a.count == 3 && a[0].isClosed && a[0][1] == P(15, -20) && a[1][0] == P(11, -19) && a[1][1] == P(13, -17) && a[1][2] == P(16, -16.5))
        #expect(a[2].hasWeights && a[2].range.upperBound >= 3)
        for i in 0..<20 { #expect(abs(far(a[2][Double(i) / 10], a[2][0]) - 0) <= 10.0001) }
        #expect(Curve<P>.curves(svg: "M0 0 L") == nil && Curve<P>.curves(svg: "L1 1") == nil && Curve<P>.curves(svg: "")?.isEmpty == true && Curve<P>.curves(svg: "M0 0 X1") == nil)
        #expect(Curve(lines: [P(0, 0), P(1.5, -0.25)]).svg() == "M0 0 L1.5 -0.25")
    }
}

@Suite struct Moving {
    @Test func `rides keep to their limits`() {
        for (d, v, a, j) in [(10.0, 2.0, 4.0, 20.0), (0.5, 9, 4, 20), (0.01, 9, 40, 2), (100, 3, 1, .infinity), (1, 30, 1, .infinity), (5, 2, 100, 3)] {
            let r = Travel(distance: d, speed: v, acceleration: a, jerk: j)
            var last = 0.0
            for i in 0...1000 {
                let t = r.duration * Double(i) / 1000
                #expect(r[t] >= last - 1e-9 && r.speed(at: t) <= v + 1e-9 && r.speed(at: t) >= -1e-6 && abs(r.acceleration(at: t)) <= a + 1e-9); last = r[t]
            }
            #expect(abs(r[r.duration * 0.999999] - d) < 1e-3 * d && r[r.duration] == d && r[-1] == 0 && r[r.duration + 5] == d)
        }
        #expect(Travel(distance: 0, speed: 1, acceleration: 1).duration == 0)
    }
    @Test func `frames don't twist`() {
        let ring = Curve(through: [Q(0, 0, 0), Q(4, 1, 0), Q(5, 2, 4), Q(1, 0, 5)], .smooth, isClosed: true), f = ring.frames(count: 200, up: Q(0, 1, 0))
        for (a, b) in zip(f, f.dropFirst()) { #expect(far(a.up, b.up) < 0.1 && abs((a.up * a.forward).sum()) < 1e-9 && abs(far(a.side, .zero) - 1) < 1e-9) }
        #expect(far(f[0].up, f[199].up) < 1e-9)
    }
    @Test func `surfaces`() {
        let half = Curve(around: Q(0, 0, 0), axes: (Q(0, -2, 0), Q(2, 0, 0)), to: .pi), ball = Surface(turning: half, around: Q(0, 1, 0))
        for i in 0...20 { for k in 0...20 {
            let s = ball.sample(u: ball.u.upperBound * Double(i) / 20, v: ball.v.upperBound * Double(k) / 20)
            #expect(abs(far(s.point, .zero) - 2) < 1e-12 && abs(abs((s.normal * s.point).sum()) - 2) < 1e-4)
        } }
        let grid = (0..<5).map { i in (0..<6).map { k in Q(Double(i), Double(k), sin(Double(i * k) / 5)) } }, skin = Surface(through: grid), net = Surface(pulledBy: grid)
        for i in 0..<5 { for k in 0..<6 { #expect(far(skin[Double(i), Double(k)], grid[i][k]) < 1e-9) } }
        #expect(far(net[0, 0], grid[0][0]) < 1e-12 && far(net[2, 3], grid[4][5]) < 1e-12)
        let e = 1e-6, s = net.sample(u: 0.8, v: 1.7)
        #expect(far((net[0.8 + e, 1.7] - net[0.8 - e, 1.7]) / (2 * e), s.alongU) < 1e-6 && far((net[0.8, 1.7 + e] - net[0.8, 1.7 - e]) / (2 * e), s.alongV) < 1e-6)
        let a = Curve(lines: [Q(0, 0, 0), Q(1, 0, 0), Q(2, 1, 0)]), b = Curve(bezier: [Q(0, 0, 3), Q(1, 2, 3), Q(2, 0, 3)]), ruled = Surface(from: a, to: b)
        #expect(far(ruled[0.5, 0.25], (a[0.5] + b[0.25]) / 2) < 1e-12)
        let tube = Surface(moving: Curve(around: .zero, axes: (P(0.5, 0), P(0, 0.5))), along: Curve(lines: [Q(0, 0, 0), Q(0, 0, 9)]))
        for i in 0...10 { let p = tube[tube.u.upperBound * Double(i) / 10, 1]; #expect(abs(far(p, Q(0, 0, p.z)) - 0.5) < 1e-6) }
        let m = ball.mesh(across: 24, along: 12); #expect(m.points.count == 25 * 13 && m.indices.count == 24 * 12 * 6)
        #expect(far(Surface(over: [a, b, a])[1, 0.25], b[0.25]) < 1e-9)
    }
}

@Suite struct Sampling {
    @Test func `many places at once are the same places`() {
        for c in [Curve(through: dots, .smooth), Curve(through: dots, .smoother), Curve(around: P(3, 3), axes: (P(5, 0), P(1, 4))), Curve(pulledBy: dots, knots: [0, 0, 0, 0, 1, 1.5, 3, 4, 4, 4, 4]), Curve(bezier: dots + dots)] {
            let s = CurveSampler(c), e = c.range.upperBound
            for n in [1, 7, 100, 1003] {
                var p = [SIMD2<Float>](repeating: .zero, count: n), m = p.mutableSpan
                s.write(into: &m, from: 0, to: e)
                for i in 0..<n { let t = n > 1 ? e * Double(i) / Double(n - 1) : 0; #expect(far(P(p[i]), c[t]) < 4e-5, "\(c.degree) \(n) \(i)") }
            }
            let t = (0..<500).map { Float(e) * Float($0 * 37 % 500) / 499 }
            var q = [SIMD4<Float>](repeating: .zero, count: 500), m = q.mutableSpan
            s.write(into: &m, at: t.span)
            for i in 0..<500 { #expect(far(P(Double(q[i].x), Double(q[i].y)), c[Double(t[i])]) < 4e-5 && q[i].w == 1) }
        }
    }
    @Test func `the GPU finds the same places`() throws {
        var gpu = try MetalDevice()
        let evaluator = try CurveEvaluator(&gpu)
        for c in [Curve(through: dots, .smooth), Curve(through: dots, .smoother), Curve(around: P(3, 3), axes: (P(5, 0), P(1, 4)))] {
            let table = try evaluator.table(for: CurveSampler(c), &gpu), out = try gpu.makeBuffer(byteCount: 1000 * 32), at = try gpu.makeBuffer(byteCount: 4000), e = Float(c.range.upperBound)
            let t = (0..<1000).map { e * Float($0 * 7 % 1000) / 999 }
            try gpu.write(t.span.bytes, to: at, at: 0)
            for isEven in [true, false] {
                try gpu.wait(for: gpu.submit([isEven ? evaluator.job(for: table, into: out, count: 1000, from: 0, to: e) : evaluator.job(for: table, at: at, into: out, count: 1000)]))
                var p = [SIMD4<Float>](repeating: .zero, count: 2000)
                var m = p.mutableSpan, b = m.mutableBytes
                try gpu.read(out, at: 0, into: &b)
                for i in 0..<1000 {
                    let s = c.sample(at: Double(isEven ? e * Float(i) / 999 : t[i])), q = p[2 * i], w = p[2 * i + 1]
                    #expect(far(P(Double(q.x), Double(q.y)), s.point) < 1e-4 && far(P(Double(w.x), Double(w.y)), s.velocity) < 2e-3)
                }
            }
        }
    }
}
