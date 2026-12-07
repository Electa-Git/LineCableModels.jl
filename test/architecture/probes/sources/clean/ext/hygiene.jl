root(path) = joinpath(path, ".linecablemodels")
staged(f) =
    mktempdir() do path
        f(path)
    end
prefixed(f, parent) =
    Base.mktempdir(parent; prefix = "step") do path
        f(path)
    end
written(f) =
    mktemp() do path, io
        f(path, io)
    end
