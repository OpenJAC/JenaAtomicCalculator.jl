#
# checkDemoNotebooks.jl  ... runs the Pluto notebooks in demos/ with the present code and reports every cell that fails.
#
#   julia --project=. tools/checkDemoNotebooks.jl              all notebooks, one after the other, each in its own process
#   julia --project=. tools/checkDemoNotebooks.jl B4 D1        only the notebooks whose names begin with B4 or D1
#
# To be run before each release. A notebook is not touched by the test suite, and it can therefore fail or stay incomplete for months
# without notice; this is how issue #32 (missing code in the demos) arose.
#
# The exit code is 1 if anything is reported, and 0 otherwise. The following is reported for each notebook:
#   + failing : cells that raise an error, together with the error message.
#   + empty   : cells without any code or text, i.e. the placeholders of issue #32.
#   + pinned  : a project or manifest that is stored in the notebook. It ties the notebook to an old release of JAC, whereas Pluto
#               otherwise installs the latest one.
#   + refused : cells that Pluto does not run, for example since two cells define the same variable. This is checked only if Pluto is
#               installed; otherwise, a message says so.
#
# Not checked: whether the text agrees with the computed numbers. All cells are run in the order in which they are displayed, while Pluto
# orders them by their dependencies; Trapz is replaced by the same trapezoidal rule.
#
using JenaAtomicCalculator, Markdown, InteractiveUtils
ENV["GKSwstype"] = "nul"

module Trapz
    export trapz
    trapz(x, y) = sum( (x[i+1] - x[i]) * (y[i] + y[i+1]) / 2   for i = 1:length(x)-1 )
end


"""
`readNotebook(file::String)`
    ... reads the cells of a Pluto notebook in the order in which they are displayed; the texts::Array{String,1} of the cells and
        pinned::Bool, i.e. whether a project or manifest is stored in the notebook, are returned.
"""
function readNotebook(file::String)
    body, order = split(read(file, String), "# ╔═╡ Cell order:")
    cells = Dict{String,String}()
    for  part  in  split(body, "\n# ╔═╡ ")[2:end]
        head, text = split(part * "\n", "\n", limit=2);    cells[head[1:36]] = strip(text)
    end
    ids = [String(m.match)  for  m in eachmatch(r"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}", order)]
    #
    return( [get(cells, id, "")  for  id in ids  if  !startswith(id, "00000000")],  any(startswith.(ids, "00000000")) )
end


"""
`refusedByPluto(file::String)`
    ... determines the number::Int64 of cells that Pluto itself does not run; 0 is returned if Pluto is not installed.
"""
function refusedByPluto(file::String)
    if  Base.find_package("Pluto") === nothing    return( 0 )    end
    # Pluto is loaded only here, and its functions are therefore called by invokelatest()
    function countRefused(pluto)
        notebook = pluto.load_notebook_nobackup(file)
        topology = pluto.updated_topology(notebook.topology, notebook, notebook.cells)
        return( length(pluto.topological_order(topology).errable) )
    end
    #
    return( Base.invokelatest(countRefused, Base.require(Main, :Pluto)) )
end


"""
`checkNotebook(file::String)`
    ... runs all cells of the notebook in one module and prints what is wrong; the number::Int64 of problems is returned.
"""
function checkNotebook(file::String)
    texts, pinned = readNotebook(file);    nEmpty = 0;    nFailing = 0
    scope = Module(:Notebook);             Core.eval(scope, :(using Markdown, InteractiveUtils))
    for  (n, text)  in  enumerate(texts)
        if  all(line -> isempty(strip(line)) || startswith(strip(line), "#"), split(text, "\n"))
            nEmpty = nEmpty + 1;    println("  cell $n is empty");    continue
        end
        try     Base.include_string(scope, replace(text, "using Trapz" => "using Main.Trapz"), "cell $n")
        catch err
            wa = err isa LoadError  ?  err.error  :  err
            nFailing = nFailing + 1;    println("  cell $n FAILS:  ", first(sprint(showerror, wa), 300))
        end
    end
    nRefused = refusedByPluto(file)
    println(">> $(basename(file)):  $(length(texts)) cells,  $nFailing failing,  $nEmpty empty,  $nRefused refused",
            pinned ? ",  pinned" : "")
    #
    return( nFailing + nEmpty + nRefused + Int64(pinned) )
end


if  length(ARGS) == 1  &&  isfile(ARGS[1])
    exit( checkNotebook(ARGS[1]) == 0 ? 0 : 1 )
else
    # The template Z1 is empty on purpose
    demos = joinpath(@__DIR__, "..", "demos")
    files = [f  for f in readdir(demos)  if  endswith(f, ".jl")  &&  !startswith(f, "Z")  &&  (isempty(ARGS) || any(startswith.(f, ARGS)))]
    bad   = String[]
    Base.find_package("Pluto") === nothing  &&  println("Pluto is not installed; cells that are refused by Pluto are not found.")
    for  f in files
        command = `$(Base.julia_cmd()) --project=$(Base.active_project()) $(@__FILE__) $(joinpath(demos, f))`
        output  = IOBuffer();    good = success(pipeline(ignorestatus(command), stdout=output, stderr=devnull))
        for  line in split(String(take!(output)), "\n")
            if  startswith(line, ">> $f")  ||  occursin(r"^  cell \d+ (is empty|FAILS)", line)    println(line)    end
        end
        good  ||  push!(bad, f)
    end
    println("\n", length(files), " notebooks checked, ", length(bad), " with problems:  ", join(bad, ", "))
    exit( isempty(bad) ? 0 : 1 )
end
