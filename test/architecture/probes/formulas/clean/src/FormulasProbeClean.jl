module FormulasProbeClean
module Commons
function defaults end
end
module Laws
import ..Commons: defaults
const FORMULAS = (:linear, :cubic, :unit)
struct Formula{ID} end
defaults(::Type{Formula{ID}}) where {ID} = throw(ArgumentError("unknown law :$ID"))
defaults(::Type{Formula{:linear}}) = (;)
defaults(::Type{Formula{:cubic}}) = (;)
defaults(::Type{Formula{:unit}}) = (;)
rate(::Formula{:linear}, x) = x
(formula::Formula{:cubic})(::Val{:J}, x) = x^3
(formula::Formula{:unit})() = 1
end
module Kernels
const FORMULAS = ()
struct Formula{ID} end
end
end
