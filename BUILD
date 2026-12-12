load("@rules_cc//cc:defs.bzl", "cc_binary", "cc_library", "cc_test")
load("@pybind11_bazel//:build_defs.bzl", "pybind_extension")
load("@rules_python//python:defs.bzl", "py_binary")
load("@rules_python//python:pip.bzl", "compile_pip_requirements")
load("@pip//:requirements.bzl", "requirement", "all_requirements")

CPP_OPTS = [
    "-std=c++26",
    "-fopenmp",
    "-O3",
    "-march=native",
    "-ffast-math",
]

CPP_LINKOPTS = [
    "-fopenmp",
]


cc_library(
    name = "sfml",
    linkopts = [
        "-lsfml-graphics",
        "-lsfml-window",
        "-lsfml-system",
        "-lsfml-audio",
        "-lsfml-network",
    ],
    visibility = ["//visibility:public"],
)

cc_library(
    name = "storage",
    hdrs = glob([
        "xpbd/core/storage/*.hpp",
        "xpbd/core/storage/*.cpp",
    ], allow_empty = True),
    visibility = ["//visibility:public"],
)
cc_library(
    name = "xpbd",
    hdrs = glob(
        [
            "xpbd/**/*.hpp",
        ], 
        exclude = ["xpbd/tests/**"],
        allow_empty = True
    ),
    srcs = glob(
        [
            "xpbd/**/*.cpp",
        ], 
        exclude = ["xpbd/tests/**"],
        allow_empty = True
    ),
    deps = [
        "@glm_src//:glm",
        "@nlohmann_json//:json",
        "@tracy_src//:tracy",
    ],
    copts = CPP_OPTS,
    linkopts = [
        "-fopenmp",
    ],
    visibility = ["//visibility:public"],
)



cc_binary(
    name = "exe",
    srcs = glob(
        include = [
            "src/**/*.cpp",
            "src/**/*.hpp",
        ],
        exclude = [
            "xpbd/tests/*",
        ], allow_empty = True),
    deps = [
        ":sfml",
        ":xpbd",
        "@glm_src//:glm",
        "@imgui_src//:imgui",
        "@imgui_sfml_src//:imgui_sfml",
        "@tracy_src//:tracy",
        "@nlohmann_json//:json",
    ],
    copts = CPP_OPTS,
    linkopts = [
        "-fopenmp",
        "-lX11",
        "-lXrandr", 
        "-lXi",
        "-lXcursor",
        "-lxcb",
        "-lxcb-image",
        "-ludev",
        "-lGL",
        "-lfreetype",
        "-lpthread",
        "-ldl",
    ],
    data = glob(["assets/entities/*.entity"]),
)

cc_test(
    name = "storage_test",
    srcs = ["xpbd/tests/storage_test.cpp",],
    deps = [":storage"],
    copts = ["-std=c++26"],
)

pybind_extension(
    name = "xpbd_env",
    srcs = glob([
        "rl/**/*.cpp",
        "rl/**/*.hpp",
    ]),
    deps = [":xpbd"],
    copts = CPP_OPTS,
    linkopts = CPP_LINKOPTS,
)



compile_pip_requirements(
    name = "requirements",
    src = "rl/requirements.txt",
    requirements_txt = "rl/requirements_lock.txt",
)



py_binary(
    name = "training",
    srcs = glob(["rl/**/*.py"]),
    main = "rl/train.py",
    data = ["//:xpbd_env"],
    imports = [".", "rl"],
    legacy_create_init = 0,
    deps = all_requirements,
    env = {
        "OMP_WAIT_POLICY": "PASSIVE",
        "OMP_NUM_THREADS": "6",
    },
)


py_binary(
    name = "watch",
    srcs = glob(["rl/**/*.py"]),
    main = "rl/watch.py",
    data = ["//:xpbd_env",] + glob(["assets/entities/*.entity",]),
    imports = [".", "rl"],
    legacy_create_init = 0,
    deps = all_requirements,
)

py_binary(
    name = "viewer",
    srcs = glob(["rl/**/*.py"]),
    main = "rl/viewer.py",
    data = ["//:xpbd_env",] + glob([
        "assets/entities/*.entity",
        "assets/animations/**/*.json",
        ]),
    imports = [".", "rl"],
    legacy_create_init = 0,
    deps = all_requirements,
)



