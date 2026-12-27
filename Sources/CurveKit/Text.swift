// CurveKit/Text.swift
// Curves as text, as SVG writes them.

import SIMDKit

extension Curve {
    /// What SVG writes into the `d` of a path. Weights and high degrees become cubic spans that are nearer than a tolerance.
    /// - Parameter digits: How many there are after the point.
    public func svg(digits: Int = 3, tolerance: Double = 1e-3) -> String {
        let s = degree <= 3 && !hasWeights ? spans : cubic(tolerance: tolerance).spans, scale = (0..<max(digits, 0)).reduce(1.0) { a, _ in a * 10 }
        func number(_ v: Double) -> String {
            let k = Int((v.magnitude * scale).rounded()), whole = k / Int(scale), part = k % Int(scale)
            if k == 0 { return "0" }
            var t = String(part)
            t = String(repeating: "0", count: max(digits - t.utf8.count, 0)) + t
            while t.utf8.last == 48 { t.removeLast() }
            return (v < 0 ? "-" : "") + String(whole) + (part == 0 ? "" : "." + t)
        }
        func place(_ p: Place) -> String { number(p.x) + " " + number(p.y) }
        var out = "", last: Place?
        for i in 0..<s.count {
            let b = (0..<s.order).map { s.points[i * s.order + $0].xyz }
            if last.map({ ($0 - b[0]).length > 0.5 / scale }) ?? true { out += (out.isEmpty ? "M" : " M") + place(b[0]) }
            switch s.order {
            case 1: break
            case 2: out += " L" + place(b[1])
            case 3: out += " Q" + place(b[1]) + " " + place(b[2])
            default: out += " C" + place(b[1]) + " " + place(b[2]) + " " + place(b[3])
            }
            last = b[s.order - 1]
        }
        return out + (isClosed ? " Z" : "")
    }

    /// The curves in the `d` of an SVG path, one for each `M` in it, or `nil` if it isn't one. Arcs are exact.
    public static func curves(svg text: String) -> [Curve]? {
        var r = PathReader(bytes: Array(text.utf8)), all: [Curve] = [], beziers: [([Place], Bool)] = []
        var at = Place.zero, start = Place.zero, control = Place.zero, last: UInt8 = 0, isClosed = false
        func finish() {
            if !beziers.isEmpty {
                let order = beziers.reduce(2) { max($0, $1.0.count) }
                all.append(Curve(Spans(order: order, points: beziers.flatMap { Spans.raised($0.0, to: order) }, breaks: (0...beziers.count).map(Double.init), hasWeights: beziers.contains { $0.1 }, isClosed: isClosed)))
            }
            beziers = []; isClosed = false
        }
        func add(_ p: [Place]) { beziers.append(([at] + p, false)); for i in 0...p.count { beziers[beziers.count - 1].0[i].w = 1 }; at = p[p.count - 1] }
        while let c = r.command(after: last) {
            let isNear = c >= 97, big = c & 0xDF
            if last == 0, big != 77 { return nil }
            func place() -> Place? { guard let x = r.number(), let y = r.number() else { return nil }; return Place(x, y, 0, 0) + (isNear ? at : .zero) }
            // After a Z, the next line begins where the curve began.
            if isClosed, big != 77 { finish() }
            switch big {
            case 77: finish(); guard let p = place() else { return nil }; at = p; start = p
            case 76: guard let p = place() else { return nil }; add([p])
            case 72: guard let x = r.number() else { return nil }; add([Place(isNear ? at.x + x : x, at.y, 0, 0)])
            case 86: guard let y = r.number() else { return nil }; add([Place(at.x, isNear ? at.y + y : y, 0, 0)])
            case 67: guard let a = place(), let b = place(), let p = place() else { return nil }; control = b; add([a, b, p])
            case 83:
                let a = [67, 83].contains(last & 0xDF) ? at * 2 - control : at
                guard let b = place(), let p = place() else { return nil }; control = b; add([a, b, p])
            case 81: guard let a = place(), let p = place() else { return nil }; control = a; add([a, p])
            case 84: let a = [81, 84].contains(last & 0xDF) ? at * 2 - control : at; guard let p = place() else { return nil }; control = a; add([a, p])
            case 65:
                guard let rx = r.number(), let ry = r.number(), let turn = r.number(), let isLarge = r.flag(), let isSweep = r.flag(), let p = place() else { return nil }
                if rx == 0 || ry == 0 { add([p]) } else if p != at {
                    for b in Self.arc(from: at, to: p, rx.magnitude, ry.magnitude, turn * .pi / 180, isLarge, isSweep) { beziers.append((b, true)) }
                    at = p
                }
            case 90: if at != start || beziers.isEmpty { add([start]) }; at = start; isClosed = true
            default: return nil
            }
            last = c
        }
        finish()
        return r.isAtEnd ? all : nil
    }
    /// The arc between two places, as SVG says it, as spans with weights.
    private static func arc(from a: Place, to b: Place, _ rx: Double, _ ry: Double, _ turn: Double, _ isLarge: Bool, _ isSweep: Bool) -> [[Place]] {
        let (s, c) = Maths.sineAndCosine(turn), h = ((a - b) / 2).turned(-s, c)
        var rx = rx, ry = ry
        let far = (h.x * h.x) / (rx * rx) + (h.y * h.y) / (ry * ry)
        if far > 1 { rx *= far.squareRoot(); ry *= far.squareRoot() }
        let q = rx * rx * h.y * h.y + ry * ry * h.x * h.x, k = (max(rx * rx * ry * ry - q, 0) / q).squareRoot() * (isLarge == isSweep ? -1 : 1)
        let m = Place(k * rx * h.y / ry, -k * ry * h.x / rx, 0, 0), middle = m.turned(s, c) + (a + b) / 2
        let from = Maths.angle(y: (h.y - m.y) / ry, x: (h.x - m.x) / rx)
        var by = Maths.angle(y: (-h.y - m.y) / ry, x: (-h.x - m.x) / rx) - from
        if isSweep, by < 0 { by += 2 * .pi } else if !isSweep, by > 0 { by -= 2 * .pi }
        let one = Curve<SIMD2<Double>>(around: middle.lowHalf, axes: (SIMD2(rx * c, rx * s), SIMD2(-ry * s, ry * c)), from: from, to: from + by).spans
        var all = (0..<one.count).map { Array(one.points[$0 * 3..<$0 * 3 + 3]) }
        all[0][0] = Place(a.x, a.y, 0, 1); all[all.count - 1][2] = Place(b.x, b.y, 0, 1)
        return all
    }
}

/// Reads numbers and letters of an SVG path.
private struct PathReader {
    let bytes: [UInt8]
    var i = 0
    var isAtEnd: Bool { i == bytes.count }
    private mutating func skip() { while i < bytes.count, [32, 9, 10, 13, 12, 44].contains(bytes[i]) { i += 1 } }
    /// The next letter, or the one before again if numbers go on.
    mutating func command(after last: UInt8) -> UInt8? {
        skip()
        if isAtEnd { return nil }
        let c = bytes[i]
        if 65...90 ~= c & 0xDF, c >= 65 { i += 1; return c }
        // More places after an M are lines.
        return last == 0 || last & 0xDF == 90 ? nil : last == 77 ? 76 : last == 109 ? 108 : last
    }
    mutating func flag() -> Bool? { skip(); guard !isAtEnd, 48...49 ~= bytes[i] else { return nil }; i += 1; return bytes[i - 1] == 49 }
    mutating func number() -> Double? {
        skip()
        let start = i
        if i < bytes.count, bytes[i] == 43 || bytes[i] == 45 { i += 1 }
        var hasPoint = false, hasDigit = false
        while i < bytes.count, 48...57 ~= bytes[i] || bytes[i] == 46 && !hasPoint { if bytes[i] == 46 { hasPoint = true } else { hasDigit = true }; i += 1 }
        if hasDigit, i < bytes.count, bytes[i] & 0xDF == 69 {
            var k = i + 1
            if k < bytes.count, bytes[k] == 43 || bytes[k] == 45 { k += 1 }
            if k < bytes.count, 48...57 ~= bytes[k] { while k < bytes.count, 48...57 ~= bytes[k] { k += 1 }; i = k }
        }
        guard hasDigit else { i = start; return nil }
        // In Swift, a number needs a digit on both sides of its point.
        var t = String(decoding: bytes[start..<i], as: UTF8.self)
        if t.utf8.first == 43 { t.removeFirst() }
        if t.utf8.first == 46 { t = "0" + t } else if t.utf8.starts(with: [45, 46]) { t = "-0" + t.dropFirst() }
        if t.utf8.last == 46 { t += "0" }
        return Double(t)
    }
}
