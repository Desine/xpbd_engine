load("@rules_cc//cc:defs.bzl", "cc_library")

ENABLE_TRACY = False


cc_library(
    name = "imgui",
    srcs = [
        "imgui.cpp",
        "imgui_draw.cpp",
        "imgui_tables.cpp",
        "imgui_widgets.cpp",
    ],
    hdrs = [
        "imgui.h",
        "imconfig.h",
        "imgui_internal.h",
        "imstb_rectpack.h",
        "imstb_textedit.h",
        "imstb_truetype.h",
    ],
    includes = ["."],
    visibility = ["//visibility:public"],
)

cc_library(
    name = "imgui_sfml",
    srcs = ["imgui-SFML.cpp"],
    hdrs = glob(["*.h"], allow_empty = True),
    includes = ["."],
    deps = [
        "@//:sfml",
        "@imgui_src//:imgui",
    ],
    visibility = ["//visibility:public"],
)

cc_library(
    name = "sol",
    hdrs = glob([
        "include/**/*.hpp",
        "include/**/*.h",
    ], allow_empty = True),
    strip_include_prefix = "include/",
    deps = ["@lua"],
    visibility = ["//visibility:public"],
)



cc_library(
    name = "tracy",
    srcs = ["public/TracyClient.cpp"] if ENABLE_TRACY else [],
    hdrs = glob([
        "public/**/*.h",
        "public/**/*.hpp",
    ], allow_empty = True),
    textual_hdrs = glob([
        "public/**/*.cpp",
    ], allow_empty = True),
    includes = ["public"],
    defines = ["TRACY_ENABLE"] if ENABLE_TRACY else [],
    linkopts = ["-pthread", "-ldl"] if ENABLE_TRACY else [],
    alwayslink = True,
    visibility = ["//visibility:public"],
)

    
