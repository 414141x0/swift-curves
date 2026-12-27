// CurveKit/Point.swift
// Places that a curve can go through.

/// A place in a plane or in space, with single or double precision.
public protocol CurvePoint: Equatable, Sendable {
    /// Two or three.
    static var dimensions: Int { get }
    init(_ all: SIMD4<Double>)
    /// The place, with zero for what it doesn't have.
    var all: SIMD4<Double> { get }
}
/// `Float` or `Double`.
public protocol CurveScalar { init(_ v: Double); var double: Double { get } }
extension Float: CurveScalar { @inlinable public var double: Double { Double(self) } }
extension Double: CurveScalar { @inlinable public var double: Double { self } }

extension SIMD2: CurvePoint where Scalar: CurveScalar {
    public static var dimensions: Int { 2 }
    @inlinable public init(_ a: SIMD4<Double>) { self.init(Scalar(a.x), Scalar(a.y)) }
    @inlinable public var all: SIMD4<Double> { SIMD4(x.double, y.double, 0, 0) }
}
extension SIMD3: CurvePoint where Scalar: CurveScalar {
    public static var dimensions: Int { 3 }
    @inlinable public init(_ a: SIMD4<Double>) { self.init(Scalar(a.x), Scalar(a.y), Scalar(a.z)) }
    @inlinable public var all: SIMD4<Double> { SIMD4(x.double, y.double, z.double, 0) }
}

/// A place while something is worked out, or a place times its weight, and the weight.
typealias Place = SIMD4<Double>

extension SIMD4<Double> {
    @inline(__always) var xyz: Place { Place(x, y, z, 0) }
    /// What is seen of a place with a weight.
    @inline(__always) var seen: Place { var p = self / w; p.w = 0; return p }
    @inline(__always) func dot(_ b: Place) -> Double { let p = self * b; return p.x + p.y + p.z }
    @inline(__always) var squared: Double { dot(self) }
    var length: Double { squared.squareRoot() }
    /// One long, or nothing if it has no direction.
    var unit: Place { let l = length; return l > 1e-300 ? self / l : .zero }
    @inline(__always) func cross(_ b: Place) -> Place { Place(y * b.z - z * b.y, z * b.x - x * b.z, x * b.y - y * b.x, 0) }
    /// How far to the left of this direction another one is, in a plane.
    @inline(__always) func turn(_ b: Place) -> Double { x * b.y - y * b.x }
    /// A quarter of a turn from x towards y.
    @inline(__always) var left: Place { Place(-y, x, 0, 0) }
    func turned(_ s: Double, _ c: Double) -> Place { Place(x * c - y * s, x * s + y * c, z, 0) }
    @inline(__always) func mixed(_ b: Place, _ t: Double) -> Place { self + (b - self) * t }
    /// The smaller number of both, on each axis.
    @inline(__always) func least(_ b: Place) -> Place { replacing(with: b, where: b .< self) }
    @inline(__always) func most(_ b: Place) -> Place { replacing(with: b, where: b .> self) }
}
