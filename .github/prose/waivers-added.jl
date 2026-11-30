# Print a warning annotation of GitHub Actions for each waiver that a change adds.
#
# Usage: `julia --startup-file=no waivers-added.jl <base> <change>`. The arguments are the
# paths of the waiver file before and after the change, and a file that does not exist has no
# entries. The change adds an entry when the base has fewer entries equal to it, key for key.
# A new text makes a new entry. The script prints one line per added entry and nothing for a
# change that adds none. The line is the command
# `::warning file=.github/waivers.toml,title=Waiver added::<tool> <rule> in <file>: <reason>`.

using TOML

"""
The entries `[[waiver]]` of the waiver file `path`.
"""
waivers(path) = isfile(path) ? get(TOML.parsefile(path), "waiver", Any[]) : Any[]

"""
`text` with `%` and its line breaks escaped, as the message of a command of GitHub Actions
takes them.
"""
escaped(text) = replace(string(text), '%' => "%25", '\r' => "%0D", '\n' => "%0A")

# The keys that a warning names.
const KEYS = ("tool", "rule", "file", "reason")

function main(base, change)
    remaining = waivers(base)
    for entry in waivers(change)
        k = findfirst(isequal(entry), remaining)
        if k !== nothing
            deleteat!(remaining, k)
            continue
        end
        tool, rule, file, reason = (get(entry, key, "") for key in KEYS)
        println("::warning file=.github/waivers.toml,title=Waiver added::",
            escaped("$tool $rule in $file: $reason"))
    end
end

main(ARGS...)
