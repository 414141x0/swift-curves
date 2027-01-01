// swift-tools-version: 6.4

import PackageDescription

let settings: [SwiftSetting] = [
    .enableExperimentalFeature("Lifetimes"), .enableUpcomingFeature("InternalImportsByDefault"), .swiftLanguageMode(.v6), .strictMemorySafety(),
]

let package = Package(
    name: "swift-curves",
    platforms: [.macOS("27.0"), .iOS("27.0"), .tvOS("27.0"), .watchOS("27.0"), .visionOS("27.0")],
    products: [.library(name: "CurveKit", targets: ["CurveKit"]), .library(name: "CurveKitGPU", targets: ["CurveKitGPU"])],
    dependencies: [
        .package(url: "https://github.com/414141x0/swift-simd.git", from: "0.3.1"),
        .package(url: "https://github.com/414141x0/swift-gpu.git", .upToNextMinor(from: "0.8.0")),
        .package(url: "https://github.com/414141x0/swift-shaders.git", .upToNextMinor(from: "0.2.0")),
    ],
    targets: [
        .target(name: "CurveKit", dependencies: [.product(name: "SIMDKit", package: "swift-simd")], swiftSettings: settings),
        .target(name: "CurveKitGPU", dependencies: ["CurveKit", .product(name: "GPU", package: "swift-gpu"), .product(name: "Shaders", package: "swift-shaders"), .product(name: "ShaderDialect", package: "swift-shaders")], swiftSettings: settings),
        .testTarget(name: "CurveKitTests", dependencies: ["CurveKit", "CurveKitGPU", .product(name: "GPUMetal", package: "swift-gpu")], resources: [.copy("Files")], swiftSettings: settings),
    ]
)
