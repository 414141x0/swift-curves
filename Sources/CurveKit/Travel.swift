// CurveKit/Travel.swift
// Going along something with a speed that a machine, a camera or an eye can follow.

import SIMDKit

/// How far something has come at a time, if it begins and ends at rest and never goes faster, speeds up more, or changes that faster than it may.
///
///     let way = curve.measured()
///     let ride = Travel(distance: way.length, speed: 2, acceleration: 4, jerk: 20)
///     curve[way.parameter(at: ride[time])]
public struct Travel: Equatable, Sendable {
    public let distance: Double
    /// How long it takes.
    public let duration: Double
    /// Stretches of time with the same jerk: when each begins, and where, how fast and how much faster it is there.
    private let parts: [(start: Double, place: SIMD4<Double>)]
    public static func == (a: Travel, b: Travel) -> Bool { a.distance == b.distance && a.duration == b.duration && a.parts.elementsEqual(b.parts) { $0 == $1 } }

    /// - Parameter jerk: How fast the acceleration may change. Without it, it changes at once, which one can feel.
    public init(distance: Double, speed: Double, acceleration: Double, jerk: Double = .infinity) {
        let d = max(distance, 0), v = max(speed, 1e-300), a = max(acceleration, 1e-300)
        self.distance = d
        /// How long it takes to get to a speed, and how long its acceleration grows for that.
        func rise(_ v: Double) -> (whole: Double, grow: Double) {
            if !jerk.isFinite { return (v / a, 0) }
            let g = min(a / jerk, (v / jerk).squareRoot())
            return (v / (g * jerk) + g, g)
        }
        // Getting up to a speed and down again takes as much way as half of the speed for that time.
        var top = v
        if rise(v).whole * v > d {
            var low = 0.0, high = v
            for _ in 0..<100 { let m = (low + high) / 2; if rise(m).whole * m > d { high = m } else { low = m } }
            top = low
        }
        let (t, g) = d > 0 ? rise(max(top, 1e-300)) : (0, 0), j = jerk.isFinite ? jerk : 0, cruise = d > 0 ? max(d / max(top, 1e-300) - t, 0) : 0
        var parts: [(start: Double, place: SIMD4<Double>)] = [], at = SIMD4<Double>(0, 0, 0, 0), now = 0.0
        func go(_ time: Double, _ jerk: Double, _ jump: Double? = nil) {
            if let jump { at.z = jump }
            at.w = jerk
            if time > 0 { parts.append((now, at)) }
            at = Self.after(time, at); now += time
        }
        let most = jerk.isFinite ? 0 : a
        go(g, j, most); go(t - 2 * g, 0); go(g, -j)
        go(cruise, 0, 0)
        go(g, -j, -most); go(t - 2 * g, 0); go(g, j)
        self.parts = parts; duration = now
    }
    private static func after(_ t: Double, _ p: SIMD4<Double>) -> SIMD4<Double> {
        SIMD4(p.x + t * (p.y + t * (p.z / 2 + t * p.w / 6)), p.y + t * (p.z + t * p.w / 2), p.z + t * p.w, p.w)
    }
    private func state(_ t: Double) -> SIMD4<Double> {
        guard t > 0, let last = parts.last(where: { $0.start <= t }) else { return .zero }
        return t >= duration ? SIMD4(distance, 0, 0, 0) : Self.after(t - last.start, last.place)
    }
    /// How far it is at a time.
    public subscript(time: Double) -> Double { min(state(time).x, distance) }
    public func speed(at time: Double) -> Double { state(time).y }
    public func acceleration(at time: Double) -> Double { state(time).z }
}
