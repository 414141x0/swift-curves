// CurveKitGPU/CurveEvaluator.swift
// Many places of a curve, worked out by the GPU.

public import CurveKit
public import GPU
import Shaders

/// Works out places of curves on the GPU, where they are to be drawn.
///
///     let evaluator = try CurveEvaluator(device)
///     let table = try evaluator.table(for: CurveSampler(curve), device)
///     let places = try device.makeArray(of: CurveEvaluator.Place.self, count: 100_000)
///     try await device.run(evaluator.job(for: table, into: places, from: 0, to: 1))
///
/// A shader of your own gets a table as well, and reads it with ``ShaderCurve``.
public struct CurveEvaluator: Sendable {
    /// A curve in the memory of the GPU.
    public struct Table: Sendable {
        public let numbers: GPUArray<SIMD4<Float>>
        public let spans: UInt32, stride: UInt32
    }
    /// A place and its derivative, with a 1 and a 0 at their ends.
    public typealias Place = InlineArray<2, SIMD4<Float>>
    private let evenly: GPUKernel, anywhere: GPUKernel

    public init(_ device: some GPUDevice) throws(GPUError) {
        @Sendable func write(_ p: KernelInputs, _ curve: ShaderCurve, _ places: Writes<SIMD4<Float>>, _ t: float) {
            let (at, way) = curve[t]
            places[p.own, 0] = float4(at, 1); places[p.own, 1] = float4(way, 0)
        }
        evenly = try device.makeKernel(.kernel("evenly") { p in
            let curve = ShaderCurve(p), places = p.writes(float4.self, each: 2), start = p.value(float.self), step = p.value(float.self)
            write(p, curve, places, fma(float(p.index), step, start))
        })
        anywhere = try device.makeKernel(.kernel("anywhere") { p in
            let curve = ShaderCurve(p), places = p.writes(float4.self, each: 2), at = p.reads(float.self)
            write(p, curve, places, at[p.index])
        })
    }
    /// - Parameter curve: Of a degree up to 7. Others can be made `cubic` first.
    public func table(for curve: CurveSampler, _ device: some GPUDevice) throws(GPUError) -> Table {
        let all = curve.table
        precondition(!all.isEmpty, "Curves of a degree above 7 can't be on the GPU")
        return Table(numbers: try device.makeArray(all.span), spans: UInt32(all.count / curve.stride), stride: UInt32(curve.stride))
    }
    /// Fills an array with places at evenly spread parameters.
    public func job(for table: Table, into places: GPUArray<Place>, from a: Float, to b: Float) -> GPUJob {
        let n = places.count
        return GPUJob(evenly, count: n, GPUArguments(table.numbers, table.spans, table.stride, places.bound(to: SIMD4<Float>.self), a, n > 1 ? (b - a) / Float(n - 1) : 0))
    }
    /// The same at the parameters in an array. There must be room for as many places.
    public func job(for table: Table, at parameters: GPUArray<Float>, into places: GPUArray<Place>) -> GPUJob {
        GPUJob(anywhere, count: parameters.count, GPUArguments(table.numbers, table.spans, table.stride, places[..<parameters.count].bound(to: SIMD4<Float>.self), parameters))
    }
}
