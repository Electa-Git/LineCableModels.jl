temporary() = joinpath(tempdir(), "x")
staged() = mktempdir()
named() = Base.tempname()
home() = homedir()
kept(f) =
    mktempdir(; cleanup = false) do path
        f(path)
    end
held(f) =
    mktempdir(cleanup = true) do path
        f(path)
    end
applied(f) = mktempdir(f)
written() = mktemp()
removed(f) =
    mktempdir() do path
        f(path)
    end
