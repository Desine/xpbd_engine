load("@rules_cc//cc:defs.bzl", "cc_library")

config_setting(
    name = "tracy_enabled",
    values = {"define": "tracy_enable=true"},
)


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
    srcs = select({
        ":tracy_enabled": ["public/TracyClient.cpp"],
        "//conditions:default": [],
    }),
    hdrs = glob([
        "public/**/*.h",
        "public/**/*.hpp",
    ], allow_empty = True),
    textual_hdrs = glob([
        "public/**/*.cpp",
    ], allow_empty = True),
    includes = ["public"],
    defines = select({
        ":tracy_enabled": [
            "TRACY_ENABLE",
            #'TRACY_DEFAULT_HOST=\\"127.0.0.1\\"',
        ],
        "//conditions:default": [],
    }),
    linkopts = select({
        ":tracy_enabled": ["-pthread", "-ldl"],
        "//conditions:default": [],
    }),
    visibility = ["//visibility:public"],
)
    
    
