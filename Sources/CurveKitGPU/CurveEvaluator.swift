// CurveKitGPU/CurveEvaluator.swift
// Many places of a curve, worked out by the GPU.

public import CurveKit
public import GPU

/// Works out places of curves on the GPU, where they are to be drawn.
///
///     let evaluator = try CurveEvaluator(device)
///     let table = try evaluator.table(for: CurveSampler(curve), device)
///     let places = try device.makeArray(of: CurveEvaluator.Place.self, count: 100_000)
///     try await device.run(evaluator.job(for: table, into: places, from: 0, to: 1))
///
/// To use a curve in a shader of your own, put `CurveSampler.metal` into its source.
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
        let source = "#include <metal_stdlib>\nusing namespace metal;\n" + CurveSampler.metal + """
            struct Place { float4 at, way; };
            struct Arguments { const device float4 *table; device Place *out; const device float *at; uint spans, stride; float start, step; };
            kernel void evenly(constant Arguments &a [[buffer(0)]], uint i [[thread_position_in_grid]]) {
                float3 way, p = curve_place(a.table, a.spans, a.stride, fma(float(i), a.step, a.start), way);
                a.out[i] = { float4(p, 1), float4(way, 0) };
            }
            kernel void anywhere(constant Arguments &a [[buffer(0)]], uint i [[thread_position_in_grid]]) {
                float3 way, p = curve_place(a.table, a.spans, a.stride, a.at[i], way);
                a.out[i] = { float4(p, 1), float4(way, 0) };
            }
            """
        evenly = try device.makeKernel(source: source, function: "evenly"); anywhere = try device.makeKernel(source: source, function: "anywhere")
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
        return GPUJob(evenly, count: n, GPUArguments(table.numbers, places, GPUPointer<Float>.null, table.spans, table.stride, a, n > 1 ? (b - a) / Float(n - 1) : 0))
    }
    /// The same at the parameters in an array. There must be room for as many places.
    public func job(for table: Table, at parameters: GPUArray<Float>, into places: GPUArray<Place>) -> GPUJob {
        GPUJob(anywhere, count: parameters.count, GPUArguments(table.numbers, places[..<parameters.count], parameters, table.spans, table.stride, Float(0), Float(0)))
    }
}
