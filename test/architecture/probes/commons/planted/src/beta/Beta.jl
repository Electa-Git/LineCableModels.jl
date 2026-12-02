module Beta
import ..Commons
function uses(m)
    Commons.shared(1) + Commons.undocumented(1) + Commons.untested(1) +
    Commons.ideal_transposition!(m)[1] + Commons.hidden_wrapper([1])[1]
end
c0() = 299792458
mu(T) = 4 * (one(T) * π) * (one(T) * 10)^(-7)
mu_product() = 4e-7 * π
mu_value() = 1.25663706212e-6
end
