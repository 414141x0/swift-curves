// CurveKitGPU/CurveEvaluator.swift
// Many places of a curve, worked out by the GPU.

public import CurveKit
public import GPU

/// Works out places of curves on the GPU, where they are to be drawn.
///
///     let evaluator = try CurveEvaluator(&device)
///     let table = try evaluator.table(for: CurveSampler(curve), &device)
///     let job = evaluator.job(for: table, into: places, count: 100_000, from: 0, to: 1)
///     try device.wait(for: device.submit([job]))
///
/// To use a curve in a shader of your own, put `CurveSampler.metal` into its source.
public struct CurveEvaluator: Sendable {
    /// A curve in the memory of the GPU.
    public struct Table: Sendable {
        public let buffer: GPUBuffer
        public let spans: UInt32, stride: UInt32
    }
    private let evenly: GPUKernel, anywhere: GPUKernel

    public init(_ device: inout some GPUDevice) throws(GPUError) {
        let source = "#include <metal_stdlib>\nusing namespace metal;\n" + CurveSampler.metal + """
            struct Arguments { const device float4 *table; device float4 *out; const device float *at; uint spans, stride; float start, step; };
            kernel void evenly(constant Arguments &a [[buffer(0)]], uint i [[thread_position_in_grid]]) {
                float3 way, p = curve_place(a.table, a.spans, a.stride, fma(float(i), a.step, a.start), way);
                a.out[2 * i] = float4(p, 1); a.out[2 * i + 1] = float4(way, 0);
            }
            kernel void anywhere(constant Arguments &a [[buffer(0)]], uint i [[thread_position_in_grid]]) {
                float3 way, p = curve_place(a.table, a.spans, a.stride, a.at[i], way);
                a.out[2 * i] = float4(p, 1); a.out[2 * i + 1] = float4(way, 0);
            }
            """
        evenly = try device.makeKernel(source: source, function: "evenly"); anywhere = try device.makeKernel(source: source, function: "anywhere")
    }
    /// - Parameter curve: Of a degree up to 7. Others can be made `cubic` first.
    public func table(for curve: CurveSampler, _ device: inout some GPUDevice) throws(GPUError) -> Table {
        let all = curve.table
        precondition(!all.isEmpty, "Curves of a degree above 7 can't be on the GPU")
        let b = try device.makeBuffer(byteCount: all.count * 16)
        try device.write(all.span.bytes, to: b, at: 0)
        return Table(buffer: b, spans: UInt32(all.count / curve.stride), stride: UInt32(curve.stride))
    }
    /// Places at evenly spread parameters. For each it writes the place and its derivative, four floats each.
    public func job(for table: Table, into places: GPUBuffer, count: Int, from a: Float, to b: Float) -> GPUJob {
        GPUJob(evenly, count: count, arguments: arguments(table, places, places, a, count > 1 ? (b - a) / Float(count - 1) : 0), buffers: [table.buffer, places])
    }
    /// The same at parameters in a buffer, a float each.
    public func job(for table: Table, at parameters: GPUBuffer, into places: GPUBuffer, count: Int) -> GPUJob {
        GPUJob(anywhere, count: count, arguments: arguments(table, places, parameters, 0, 0), buffers: [table.buffer, parameters, places])
    }
    private func arguments(_ t: Table, _ out: GPUBuffer, _ at: GPUBuffer, _ start: Float, _ step: Float) -> GPUArguments {
        var a = GPUArguments()
        a.append(t.buffer.address); a.append(out.address); a.append(at.address)
        a.append(t.spans); a.append(t.stride); a.append(start); a.append(step)
        return a
    }
}
