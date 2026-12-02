"""Repository rule that exposes Boost headers to Bazel.

On Linux, Boost comes from the system (`libboost-graph-dev` in run-prereq.sh),
whose headers live in a built-in compiler include directory, so the generated
`@boost_local//:boost` target is empty.

On macOS, Homebrew's include folder is not a built-in include directory, and
Bazel rejects absolute `-isystem` paths outside the execution root. So the
Homebrew `boost` folder is symlinked into this repository and declared as
headers. Set `DV_BOOST_INCLUDE_DIR` to the folder that contains `boost/` to
override the `brew --prefix boost` lookup.
"""

_BOOST_HEADERS_BUILD = """
cc_library(
    name = "boost",
    hdrs = glob(["boost/**"]),
    includes = ["."],
    visibility = ["//visibility:public"],
)
"""

_EMPTY_BUILD = """
cc_library(
    name = "boost",
    visibility = ["//visibility:public"],
)
"""

def _find_include_dir(repository_ctx):
    """Returns the folder that contains `boost/`, or "" to use system headers.

    Args:
      repository_ctx: The repository context of the `boost_local` rule.
    """
    include_dir = repository_ctx.os.environ.get("DV_BOOST_INCLUDE_DIR", "")
    if include_dir:
        return include_dir
    if not repository_ctx.os.name.lower().startswith("mac"):
        return ""
    brew = repository_ctx.which("brew")
    if not brew:
        return ""
    result = repository_ctx.execute([brew, "--prefix", "boost"])
    if result.return_code != 0:
        return ""
    return result.stdout.strip() + "/include"

def _boost_local_impl(repository_ctx):
    include_dir = _find_include_dir(repository_ctx)
    if include_dir:
        boost_dir = repository_ctx.path(include_dir + "/boost")
        if not boost_dir.exists:
            msg = (
                "Boost headers not found at %s. Install Boost (for example " +
                "`brew install boost`) or set DV_BOOST_INCLUDE_DIR."
            )
            fail(msg % boost_dir)
        repository_ctx.symlink(boost_dir, "boost")
        repository_ctx.file("BUILD", _BOOST_HEADERS_BUILD)
    elif repository_ctx.os.name.lower().startswith("mac"):
        fail(
            "Boost headers not found. Install Boost (for example " +
            "`brew install boost`) or set DV_BOOST_INCLUDE_DIR.",
        )
    else:
        repository_ctx.file("BUILD", _EMPTY_BUILD)

boost_local = repository_rule(
    implementation = _boost_local_impl,
    environ = ["DV_BOOST_INCLUDE_DIR", "PATH"],
    local = True,
)
