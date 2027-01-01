// CurveKitGPU/CurveShading.swift
// A curve in a shader.

import ShaderDialect
public import Shaders

/// A curve that a shader gets as an argument: ``CurveEvaluator/Table``.
///
///     let curve = ShaderCurve(p), place = curve[p.value(float.self)].at
public struct ShaderCurve: Sendable {
    private let table: Reads<SIMD4<Float>>, spans: uint, stride: uint

    public init(_ p: some ShaderInputs) { table = p.reads(float4.self); spans = p.value(); stride = p.value() }

    /// Where the curve is at a parameter, and its derivative there.
    public subscript(_ t: float) -> (at: float3, way: float3) { place(t) }

    @OnGPU private func place(_ t: float) -> (at: float3, way: float3) {
        // Half of the spans are left out with each look.
        var low = uint(0), high = spans
        while high - low > 1 {
            let middle = (low + high) / 2
            if table[middle * stride].x <= t { low = middle } else { high = middle }
        }
        let span = table.from(low * stride), head = span[0], u = float4(repeating: saturate((t - head.x) * head.y))
        // The derivative goes along with the place.
        var p = span[stride - 1], d = float4(), k = stride - 2
        while k > 0 { d = fma(d, u, p); p = fma(p, u, span[k]); k -= 1 }
        d *= head.y
        let hasWeights = head.w > 0, at = hasWeights ? p.xyz / p.w : p.xyz
        return (at, hasWeights ? (d.xyz - at * d.w) / p.w : d.xyz)
    }
}
