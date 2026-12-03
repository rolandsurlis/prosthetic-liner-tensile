# Inverse finite element analysis of a fabric-reinforced prosthetic liner
#
# Two-region FEBio model of a liner tensile specimen: a coupled Ogden gel and a
# textile shell layer reinforced by two fibre families. The script either
# identifies the material parameters from measured force-displacement data
# (runMode = :identify) or predicts specimens with the identified parameters
# (runMode = :predict). See README.md for details.
#
# Requires Comodo.jl, FEBio.jl, FileIO, LeastSquaresOptim and an FEBio 4
# executable (FEBIO_EXEC below). Units: mm, N, MPa.

using Comodo
using Comodo.GeometryBasics
using Comodo.GLMakie
using Comodo.LinearAlgebra
using Comodo.Statistics
using Comodo.Rotations
using Comodo.BSplineKit
using FEBio
using FileIO
using FEBio.XML
using Printf
using LeastSquaresOptim # Used for inverse FEA optimisation


######
GLMakie.closeall()

function heaviside(x)
    if x==0.0
        return 0.5
    elseif x<0.0
        return 0.0
    else
        return 1.0
    end
end

function boxConstrain(x::T,lb::T,ub::T,m::T,s::T) where T<:Real     
    xb = (heaviside(m-x) * (m+tanh((x-m)/(m-lb)*s) * (m-lb))) +
         (heaviside(x-m) * (m+tanh((x-m)/(ub-m)*s) * (ub-m)))
    return xb 
end

function boxConstrain(X::Vector{T},LB::Vector{T},UB::Vector{T},MB::Vector{T}, S::Vector{T}) where T<:Real     
    Xb = deepcopy(X)
    for i in eachindex(X)
        Xb[i] = boxConstrain(X[i], LB[i], UB[i], MB[i], S[i])
    end
    return Xb 
end
    
function blerp(U, F, U_interp; splineOrder=4)
    S = BSplineKit.interpolate(U, F, BSplineOrder(splineOrder), BSplineKit.Natural())    
    return S.(U_interp)
end

# Set FEBio exec path or name
const FEBIO_EXEC = "febio4" # FEBio executable

function import_ZwickCSV_data(fileName)
    
    F = Vector{Float64}()
    U = Vector{Float64}()
    T = Vector{Float64}()
    thickness = Vector{Float64}(undef, 6)
    L0 = 0.0
    γ = 0.0 
    open(fileName) do io
        lineCount = 1
        while !FileIO.eof(io)
            t = readline(io)   
            d = split(t, ",") 
            if lineCount == 1 # headings 

            elseif lineCount == 2 # data and L0 and thicknesses
                L0 = parse(Float64, d[4])
                thickness[1] = parse(Float64, d[5])
                thickness[2] = parse(Float64, d[6])
                thickness[3] = parse(Float64, d[7])
                thickness[4] = parse(Float64, d[8])
                thickness[5] = parse(Float64, d[9])
                thickness[6] = parse(Float64, d[10])
                γ = parse(Float64, d[11])
                push!(F, parse(Float64, d[3]))
                push!(U, parse(Float64, d[2]))
                push!(T, parse(Float64, d[1])) 
            else 
                push!(F, parse(Float64, d[3]))
                push!(U, parse(Float64, d[2]))
                push!(T, parse(Float64, d[1]))
            end 
            lineCount += 1
        end
    end
    
    return F, U, T, L0, thickness, γ
end

function shiftToZero(F, u, t)

    u_0 = lerp(F, u, 0.0) # Linearly interpolate data      

    t_0 = lerp(F, t, 0.0) # Linearly interpolate data      
    ind_start = findfirst(F.>0.0)
    t_f = t[ind_start:end].-t_0 
    u_f = u[ind_start:end].-u_0
    F_f = F[ind_start:end]
    pushfirst!(t_f,0.0)
    pushfirst!(u_f,0.0)
    pushfirst!(F_f,0.0)
    return F_f, u_f, t_f, u_0, t_0
end 

function fitplane(V)
    # z=Ax+By+C
    centre = mean(V)
    M = Matrix{Float64}(undef, length(V), 3)
    for (i,v) in enumerate(V)
        M[i,:] = v-centre # Centre point around mean and make row of matrix
    end
    _, _, V = svd(M)
    N = -1.0 / V[end,end]* V[:, end]
    A = N[1]
    B = N[2]
    C = -dot(centre, N)
    return A, B, C
end


q4(F) = [QuadFace{Int}(f[1], f[3], f[5], f[7]) for f in F]   # corner nodes of the 8-node faces
optimisationMode = :angles # Two fibre families with independent parameters
w = 35.0 # Nominal specimen width [mm]

## Run settings
# runMode = :identify -> identify [c, ξ₁, ξ₂, β₁, β₂] from the specimens in simSet, from a neutral start
# runMode = :predict  -> simulate the specimens in simSet with x_identified (no fitting)
runMode = :predict
makeModelFigure = false # true saves a mesh and deformed-shape figure for each simulated specimen

# Indices into fileNames: 1 T1, 2 T3, 3 T4, 4 T5, 5 A0, 6 A15, 7 A30, 8 A45, 9 A60, 10 A75
simSet = [1, 5]            # T1 and A0 (identification)
# simSet = [2, 3, 4]       # T3-T5 (prediction)
# simSet = [6, 7, 8, 9, 10] # Off-axis specimens (prediction)

# Identified parameters (run 1, neutral start 1) [MPa, MPa, MPa, -, -]
x_identified = [0.04234417585054415,  # c
                0.027848080937275164, # ξ₁ (longitudinal fibre family)
                0.012733626477616403, # ξ₂ (circumferential fibre family)
                4.009887066356924,    # β₁
                3.1321798242858705]   # β₂

# Neutral starts: both fibre families identical
c_ini, ξ_ini, β_ini = 0.05, 0.01, 4.5    # Neutral start 1 (run 1)
# c_ini, ξ_ini, β_ini = 0.02, 0.05, 3.0  # Neutral start 2 (run 2)

LB = [1e-6, 1e-6, 1e-6, 2.0, 2.0]
UB = [c_ini*100, ξ_ini*100, ξ_ini*100, 10.0, 10.0]
SB = [1.0, 1.0, 1.0, 1.0, 1.0]
if runMode == :identify
    x0 = [c_ini, ξ_ini, ξ_ini, β_ini, β_ini]
else
    x0 = copy(x_identified)
end
MB = copy(x0) # Centre of the tanh box constraint; boxConstrain(x0, ...) returns x0


# Import experimental data
# loadNameData = joinpath(febiojl_dir(), "assets", "data", "data_uniaxial_01.csv")
# fit_data = import_csv(loadNameData)
# U_exp = fit_data["Displacement"]
# F_exp = fit_data["Force"]

pathName = joinpath(@__DIR__, "..", "data", "force_displacement") # Measured force-displacement data
outDir = joinpath(@__DIR__, "..", "results", "figures") # Figures written by this script
mkpath(outDir)
fileNames = ("Liner_charts_DC(T1).csv", 
             "Liner_charts_DC(T3).csv", 
             "Liner_charts_DC(T4).csv", 
             "Liner_charts_DC(T5).csv", 
             "Liner_charts_DC(A0).csv", 
             "Liner_charts_DC(A15).csv",
             "Liner_charts_DC(A30).csv", 
             "Liner_charts_DC(A45).csv",
             "Liner_charts_DC(A60).csv", 
             "Liner_charts_DC(A75).csv")

# dataDict = Dict{eltype(X), Int}()

struct dataStruct
    force::Vector{Vector{Float64}}
    displacement::Vector{Vector{Float64}}
    time::Vector{Vector{Float64}}
    L0::Vector{Float64}
    thickness::Vector{Vector{Float64}}    
    γ::Vector{Float64}
end

struct simStruct
    force::Vector{Vector{Float64}}
    displacement::Vector{Vector{Float64}}
    time::Vector{Vector{Float64}}
    error::Vector{Vector{Float64}}
end

numFiles = length(fileNames)
F_exp_vector = Vector{Vector{Float64}}(undef, numFiles)
U_exp_vector = Vector{Vector{Float64}}(undef, numFiles)
t_exp_vector = Vector{Vector{Float64}}(undef, numFiles)
L0_vector = Vector{Float64}(undef, numFiles)
t_vector = Vector{Vector{Float64}}(undef, numFiles)
γ_vector = Vector{Float64}(undef, numFiles)
for (i, fileName) in enumerate(fileNames)
    fileNameFull = joinpath(pathName, fileName)
    F_raw, u_raw, t_raw, L0, t, γ = import_ZwickCSV_data(fileNameFull)
    F_exp, U_exp, t_exp, _, _ = shiftToZero(F_raw, u_raw, t_raw)

    # Store imported quantities in vectors
    F_exp_vector[i] = F_exp
    U_exp_vector[i] = U_exp
    t_exp_vector[i] = t_exp
    L0_vector[i] = L0
    t_vector[i] = t
    γ_vector[i] = γ    
end

data = dataStruct(F_exp_vector, U_exp_vector, t_exp_vector, L0_vector, t_vector, γ_vector)

## Visualising graphs

colors = cgrad(:viridis)[range(0, 1, max(length(simSet), 2))]

# fig1 = Figure(size=(1200, 1000))
#global ax_graphs = Axis(fig1[1, 1], title=join([@sprintf("%.16e", x) for x ∈ boxConstrain(x0, LB, UB, MB, SB)], ", "), xlabel="Displacement [mm]", ylabel="Force [N]")
fig1 = Figure(size=(600, 500), fontsize=22) 
global ax_graphs = Axis(fig1[1, 1], xlabel="Displacement [mm]", ylabel="Force [N]")

# Experimental curves (only those in simSet)
for (j, i) in enumerate(simSet)
    lines!(ax_graphs, data.displacement[i], data.force[i], color=colors[j], linewidth=3,
       label=replace(fileNames[i], "Liner_charts_DC(" => "", ").csv" => ""))
    # lines!(ax_graphs, data.displacement[i], data.force[i], color=colors[j], linewidth=5, label=fileNames[i])
end
axislegend(ax_graphs, position=:lt)

# Simulation curve handles, indexed by file number (only simSet ones are drawn)
global HP = Vector{Any}(nothing, numFiles)
for (j, i) in enumerate(simSet)
    VP = [Point{2, Float64}(u,f) for (u,f) in zip(data.displacement[i], data.force[i])]
    HP[i] = lines!(ax_graphs, VP, color=colors[j], linewidth=2.5, linestyle=:dashdot, visible=false)
    # HP[i] = lines!(ax_graphs, VP, color=colors[j], linewidth=2, linestyle=:dashdot, visible=false)
end
screen = display(GLMakie.Screen(), fig1)



## Control parameters 

elementType = "hex20" # "hex8"
if elementType == "hex8"
    pointSpacing = 3.0/2.0
elseif elementType == "hex20"
    pointSpacing = 3.0
end

global iterationCount = 1

function objectiveFunction(x)
    
    # Constraining parameters 
    xb = boxConstrain(x, LB, UB, MB, SB)

    # Update graph title 
    ax_graphs.title = join([@sprintf("%.16e", x) for x ∈ xb], ", ")

    # Set parameters 
    if optimisationMode == :thickness
        c=xb[1]
        m=2
        ξ₁=xb[2]
        ξ₂=ξ₁
        β₁=xb[3]
        β₂=β₁
    elseif optimisationMode == :angles
        c=xb[1]
        m=2
        ξ₁=xb[2]
        ξ₂=xb[3]
        β₁=xb[4]
        β₂=xb[5]
        
    end 
    κp = c*100.0
    d = 1e-9

    shellThickness = 0.5
    
    # FEA control settings
    max_refs = 50 # Max reforms
    max_ups = 0 # Set to zero to use full-Newton iterations
    opt_iter = 10 # Optimum number of iterations
    max_retries = 5 # Maximum number of retires
    symmetric_stiffness = 1
    min_residual = 1e-20

    numTimeSteps = 20 # Number of time steps desired
    dtmax = 1.0/numTimeSteps  # Maximum time step size
    dtmin = dtmax/100.0 # Minimum time step size
    
    numSimulations = length(simSet)
    F_sim_vector = Vector{Vector{Float64}}(undef, numSimulations)
    U_sim_vector = Vector{Vector{Float64}}(undef, numSimulations)
    t_sim_vector = Vector{Vector{Float64}}(undef, numSimulations)
    
    numErrorInterp = numTimeSteps
    e_sim_vector = fill(NaN, numErrorInterp*length(simSet))    
    e_scalar = fill(NaN, numSimulations)
    for (simIndex, simCase) in enumerate(simSet)

        γ = data.γ[simCase]
        t = data.thickness[simCase] #t = fill(4.0, length(t))
        L0 = data.L0[simCase] # L0 = 50.0
        U_exp = data.displacement[simCase]
        F_exp = data.force[simCase]
        n_data_points = length(F_exp)

        displacement_prescribed = maximum(U_exp)        

        # Set fiber directions for sample  
        n₁ = Vec{3, Float64}(cosd(γ+90.0), 0.0, sind(γ+90.0))

        n₂ = Vec{3, Float64}(cosd(γ), 0.0, sind(γ))
        
        ###### 
        # Creating a hexahedral mesh for a cube 
        boxDim = [maximum(t), w, L0] # Dimensionsions for the box in each direction
        boxEl1 = ceil(Int64, boxDim[1]/pointSpacing)
        boxEl2 = ceil(Int64, boxDim[2]/pointSpacing)
        boxEl3 = ceil(Int64, (boxDim[3]*((displacement_prescribed+L0)/L0))/pointSpacing)
        if !iseven(boxEl3)
            boxEl3+=1
        end

        ## Build mesh 
        plateDim = [boxDim[2], boxDim[3]]
        plateElem = [boxEl2, boxEl3]
        Fp, V, _, _ = quadplate(plateDim, plateElem; orientation=:up)

        V1 = [Point{3, Float64}(-w/2.0, -L0/2.0, 0.0), 
            Point{3, Float64}(-w/2.0,    0.0, 0.0),
            Point{3, Float64}(-w/2.0,  L0/2.0, 0.0),  
            Point{3, Float64}( w/2.0,  L0/2.0, 0.0),
            Point{3, Float64}( w/2.0,    0.0, 0.0),
            Point{3, Float64}( w/2.0,  -L0/2.0, 0.0),
            ]     
        V2 = [p + Point{3, Float64}(0.0, 0.0, t[i]) for (i,p) in enumerate(V1)]

        A, B, C = fitplane(V2)
        Vt = [Point{3, Float64}(p[1], p[2], A*p[1] + B*p[2]+C) for p in V]

        E = fromtomesh!(Fp, V, Vt, 1+boxEl1; correspondence = :match)
        F = element2faces(E)
        CF_type = repeat(1:6, length(E)) # Allocate face color/label data 
        F_uni,indUni,c_uni = gunique(F,return_index=Val(true),return_counts=Val(true),sort_entries=true)
        Lb = isone.(c_uni)
        Fb = F_uni[Lb]
        CF_type_uni = CF_type[indUni]
        CFb_type = CF_type_uni[Lb]

        Q = RotXYZ(0.5*π, 0.0, 0.0)
        V = [GeometryBasics.Point{3, Float64}(Q*v) for v ∈ V] 

        ## 

        if elementType == "hex20"
            E, V = hex8_hex20(E,V)
            F = element2faces(E)
            indBoundary = boundaryfaceindices(F)
            Fb = F[indBoundary]
            faceType = "quad8"
        else 
            faceType = "quad4"
        end

        # Create face sets to define node sets later 
        Fb_bottom = Fb[CFb_type .== 3]
        Fb_top = Fb[CFb_type .== 4]
        Fb_fabric = Fb[CFb_type .== 2]

        if elementType == "hex20"
            E2 = ngon8_quad8(Fb_fabric)
        else
            E2 = Fb_fabric 
        end

        # # Visualisation
        # cmap_cat = Makie.Categorical(:Spectral) 
        # Fbs, Vs = separate_vertices(Fb, V)
        # Cb_Vs = simplex2vertexdata(Fbs, CFb_type, Vs)

        # fig2 = Figure(size=(1200, 1000))

        # ax1_fig2 = AxisGeom(fig2[1, 1], title="Boundary labels")
        # hp1 = meshplot!(ax1_fig2, Fbs, Vs; color=Cb_Vs, strokewidth=1.0, colormap=cmap_cat)
        # Colorbar(fig2[1, 2], hp1)

        # ax2_fig2 = AxisGeom(fig2[1, 3], title="Boundary conditions and shell layer")

        # hp2 = meshplot!(ax2_fig2, Fb, V; color=(:white, 0.25), strokewidth=0.0, transparency=true)
        # hp3 = meshplot!(ax2_fig2, Fb_fabric, V; color=:green, strokewidth=1.0)
        # hp4 = meshplot!(ax2_fig2, Fb_top, V; color=:red, strokewidth=1.0)
        # hp5 = meshplot!(ax2_fig2, Fb_bottom, V; color=:blue, strokewidth=1.0)

        # # scatter!(ax1, V, color=:black, markersize=10, depth_shift=-0.01f0)
        # screen = display(GLMakie.Screen(), fig2)


        ######
        # Define file names
        saveDir = joinpath(febiojl_dir(), "assets", "temp") # Main directory to save FEBio input and output files
        if !isdir(saveDir)
            mkdir(saveDir)
        end

        filename_FEB = joinpath(saveDir, "febioInputFile_01.feb")   # The main FEBio input file
        filename_xplt = joinpath(saveDir, "febioInputFile_01.xplt") # The XPLT file for viewing results in FEBioStudio
        filename_log = joinpath(saveDir, "febioInputFile_01_LOG.txt") # The log file featuring the full FEBio terminal output stream
        filename_disp = "febioInputFile_01_DISP.txt" # A log file for results saved in same directory as .feb file  e.g. nodal displacements
        filename_stress = "febioInputFile_01_STRESS.txt"
        filename_force = "febioInputFile_01_FORCE.txt"

        ######
        # Define febio input file XML
        doc, febio_spec_node = feb_doc_initialize()

        aen(febio_spec_node, "Module"; type="solid") # Define Module node: <Module type="solid"/>

        control_node = aen(febio_spec_node,"Control") # Define Control node: <Control>
            aen(control_node,"analysis","STATIC")               
            aen(control_node,"time_steps", numTimeSteps)
            aen(control_node,"step_size", 1.0/numTimeSteps)
            aen(control_node,"plot_zero_state",1)
            aen(control_node,"plot_range",@sprintf("%.2f, %.2f",0,-1))
            aen(control_node,"plot_level","PLOT_MAJOR_ITRS")
            aen(control_node,"plot_stride",1)
            aen(control_node,"output_level","OUTPUT_MAJOR_ITRS")
            aen(control_node,"adaptor_re_solve",1)

        time_stepper_node = aen(control_node,"time_stepper"; type = "default")
            aen(time_stepper_node,"max_retries", max_retries)
            aen(time_stepper_node,"opt_iter", opt_iter)
            aen(time_stepper_node,"dtmin", dtmin)
            aen(time_stepper_node,"dtmax", dtmax)
            aen(time_stepper_node,"aggressiveness",0)
            aen(time_stepper_node,"cutback",5e-1)
            aen(time_stepper_node,"dtforce",0)

        solver_node = aen(control_node,"solver"; type = "solid")
            aen(solver_node,"symmetric_stiffness",symmetric_stiffness)
            aen(solver_node,"equation_scheme",1)
            aen(solver_node,"equation_order","default")
            aen(solver_node,"optimize_bw",0)
            aen(solver_node,"lstol",9e-1)
            aen(solver_node,"lsmin",1e-2)
            aen(solver_node,"lsiter",5)
            aen(solver_node,"max_refs",max_refs)
            aen(solver_node,"check_zero_diagonal",0)
            aen(solver_node,"zero_diagonal_tol",0)
            aen(solver_node,"force_partition",0)
            aen(solver_node,"reform_each_time_step",1)
            aen(solver_node,"reform_augment",0)
            aen(solver_node,"diverge_reform",1)
            aen(solver_node,"min_residual",min_residual)
            aen(solver_node,"max_residual",0)
            aen(solver_node,"dtol",1e-3)
            aen(solver_node,"etol",1e-2)
            aen(solver_node,"rtol",0)
            aen(solver_node,"rhoi",0)
            aen(solver_node,"alpha",1)
            aen(solver_node,"beta",2.5e-01)
            aen(solver_node,"gamma",5e-01)
            aen(solver_node,"logSolve",0)
            aen(solver_node,"arc_length",0)
            aen(solver_node,"arc_length_scale",0)
        qn_method_node = aen(solver_node,"qn_method"; type = "BFGS")
            aen(qn_method_node,"max_ups",max_ups)
            aen(qn_method_node,"max_buffer_size",0)
            aen(qn_method_node,"cycle_buffer",0)
            aen(qn_method_node,"cmax",0)

        Globals_node = aen(febio_spec_node, "Globals")

        Constants_node = aen(Globals_node, "Constants")
        aen(Constants_node, "R", 8.3140000e-06)
        aen(Constants_node, "T", 298)
        aen(Constants_node, "F", 9.6485000e-05)

        Material_node = aen(febio_spec_node, "Material")
        material_node = aen(Material_node, "material"; id="1", name="Material1", type="Ogden unconstrained")
        aen(material_node, "c1", c)
        aen(material_node, "m1", m)
        aen(material_node, "c2", c)
        aen(material_node, "m2", -m)
        aen(material_node, "cp", κp)
        aen(material_node, "density", d)

        material_node = aen(Material_node, "material"; id="2", name="Material2", type="solid mixture")
        aen(material_node, "density", d)

        solid_node_01 = aen(material_node, "solid"; type="Ogden unconstrained")
        aen(solid_node_01, "c1", c)
        aen(solid_node_01, "m1", m)
        aen(solid_node_01, "c2", c)
        aen(solid_node_01, "m2", -m)
        aen(solid_node_01, "cp", κp)

        solid_node_02 = aen(material_node, "solid"; type="fiber-exp-pow")
        aen(solid_node_02, "ksi", ξ₁)
        aen(solid_node_02, "alpha", 0.0)
        aen(solid_node_02, "beta", β₁)
        aen(solid_node_02, "lam0", 1.0)
        mat_axis_node = aen(solid_node_02,"fiber", join([@sprintf("%.16e", x) for x ∈ n₁], ", "); type="vector")

        solid_node_03 = aen(material_node, "solid"; type="fiber-exp-pow")
        aen(solid_node_03, "ksi", ξ₂)
        aen(solid_node_03, "alpha", 0.0)
        aen(solid_node_03, "beta", β₂)
        aen(solid_node_03, "lam0", 1.0)
        mat_axis_node = aen(solid_node_03,"fiber", join([@sprintf("%.16e", x) for x ∈ n₂], ", "); type="vector")


        Mesh_node = aen(febio_spec_node, "Mesh")

        # Nodes
        Nodes_node = aen(Mesh_node, "Nodes"; name="nodeSet_all")
        for (i, v) in enumerate(V)
            aen(Nodes_node, "node", join([@sprintf("%.16e", x) for x ∈ v], ','); id=@sprintf("%i", i))
        end

        # Elements
        Elements_node = aen(Mesh_node, "Elements"; name="Part1", type=elementType)
        for (iElem, e) in enumerate(E)
            aen(Elements_node, "elem", join([@sprintf("%i", i) for i ∈ e], ", "); id=@sprintf("%i", iElem))
        end

        Elements_node = aen(Mesh_node, "Elements"; name="Part2", type=faceType)
        for (i, e) in enumerate(E2)
            iElem = i + length(E)
            aen(Elements_node, "elem", join([@sprintf("%i", i) for i ∈ e], ", "); id=@sprintf("%i", iElem))
        end

        # Node sets
        bcPrescribeList_z = "bcPrescribeList_z"
        bcSupportList_z = "bcSupportList_z"
        indNodes_bcPrescribeList_z = elements2indices(Fb_top)
        aen(Mesh_node, "NodeSet", join([@sprintf("%i", x) for x ∈ indNodes_bcPrescribeList_z], ','); name=bcPrescribeList_z)
        aen(Mesh_node, "NodeSet", join([@sprintf("%i", x) for x ∈ elements2indices(Fb_bottom)], ','); name=bcSupportList_z)

        MeshDomains_node = aen(febio_spec_node, "MeshDomains")
        SolidDomain_node = aen(MeshDomains_node, "SolidDomain"; mat="Material1", name="Part1")
        ShellDomain_node = aen(MeshDomains_node, "ShellDomain"; mat="Material2", name="Part2")
        aen(ShellDomain_node, "shell_thickness", shellThickness)

        Boundary_node = aen(febio_spec_node, "Boundary")

        bc_node = aen(Boundary_node, "bc"; name="zero_displacement_z_bottom", node_set=bcSupportList_z, type="zero displacement")
        aen(bc_node, "x_dof", 1)
        aen(bc_node, "y_dof", 1)
        aen(bc_node, "z_dof", 1)

        bc_node = aen(Boundary_node, "bc"; name="zero_displacement_xy_top", node_set=bcPrescribeList_z, type="zero displacement")
        aen(bc_node, "x_dof", 1)
        aen(bc_node, "y_dof", 1)
        aen(bc_node, "z_dof", 0)

        bc_node4 = aen(Boundary_node, "bc"; name="prescribed_disp_z", node_set=bcPrescribeList_z, type="prescribed displacement")
        aen(bc_node4, "dof", "z")
        aen(bc_node4, "value", displacement_prescribed; lc=@sprintf("%i", 1))
        aen(bc_node4, "relative", @sprintf("%i", 0))

        LoadData_node = aen(febio_spec_node, "LoadData")

        load_controller_node = aen(LoadData_node, "load_controller"; id="1", name="LC_1", type="loadcurve")
        aen(load_controller_node, "interpolate", "LINEAR")

        points_node = aen(load_controller_node, "points")
        aen(points_node, "pt", @sprintf("%.2f, %.2f", 0.0, 0.0))
        aen(points_node, "pt", @sprintf("%.2f, %.2f", 1.0, 1.0))

        Output_node = aen(febio_spec_node, "Output")

        plotfile_node = aen(Output_node, "plotfile"; type="febio", file=filename_xplt)
        aen(plotfile_node, "var"; type="displacement")
        aen(plotfile_node, "var"; type="stress")
        aen(plotfile_node, "var"; type="relative volume")
        aen(plotfile_node, "var"; type="reaction forces")
        aen(plotfile_node, "var"; type="contact pressure")
        aen(plotfile_node, "compression", @sprintf("%i", 0))

        logfile_node = aen(Output_node, "logfile"; file=filename_log)
        aen(logfile_node, "node_data"; data="ux;uy;uz", delim=",", file=filename_disp)
        aen(logfile_node, "element_data"; data="s1;s2;s3", delim=",", file=filename_stress)
        aen(logfile_node,"node_data"; data="Rx;Ry;Rz", delim=",", file=filename_force)

        #######
        # Write FEB file
        XML.write(filename_FEB, doc)

        #######
        # Run FEBio
        run_febio(filename_FEB, FEBIO_EXEC)

        #######
        # Import results
        DD_disp = read_logfile(joinpath(saveDir, filename_disp))
        DD_stress = read_logfile(joinpath(saveDir, filename_stress))
        DD_force = read_logfile(joinpath(saveDir,filename_force))

        numInc = length(DD_disp)
        incRange = 0:1:(numInc-1)

        # Create time varying vectors
        UT = fill(V, numInc)
        VT = fill(V, numInc)
        UT_mag = fill(zeros(length(V)), numInc)
        ut_mag_max = zeros(numInc)
        Uz_curve = zeros(numInc)
        @inbounds for i in 0:1:(numInc-1)
            UT[i+1] = [Point{3,Float64}(u) for u in DD_disp[i].data]
            VT[i+1] += UT[i+1]
            UT_mag[i+1] = norm.(UT[i+1])
            ut_mag_max[i+1] = maximum(UT_mag[i+1])
            Uz_curve[i+1] = mean([u[3] for u in DD_disp[i].data[indNodes_bcPrescribeList_z]])
        end

        min_p = minp([minp(V) for V in VT])
        max_p = maxp([maxp(V) for V in VT])


        Fz_curve = zeros(numInc)
        time_curve = zeros(numInc)
        for i in 0:1:numInc-1    
            Fz = [d[3] for d in DD_force[i].data]
            Fz_curve[i+1] = -sum(Fz[indNodes_bcPrescribeList_z])
            time_curve[i+1] = DD_force[i].time
        end
        ## Error
        F_sim_vector[simIndex]=Fz_curve
        U_sim_vector[simIndex]=Uz_curve
        t_sim_vector[simIndex]=time_curve

        # Interpolate fea data to a constant length
        U_interp = range(0.0, maximum(Uz_curve), numErrorInterp)
        F_fea_interp = blerp(Uz_curve, Fz_curve, U_interp)
        F_exp_interp = lerp(U_exp, F_exp, U_interp) 

        diff_vec = (F_exp_interp .- F_fea_interp)

        indStart = 1+(simIndex-1)*numErrorInterp
        e_sim_vector[indStart:indStart-1+numErrorInterp] = diff_vec

        HP[simCase][1] = [Point{2, Float64}(u,f) for (u,f) in zip(Uz_curve, Fz_curve)]
        if iterationCount == 1
            HP[simCase].visible = true
        end

        if makeModelFigure
            figM = Figure(size=(1200, 600), fontsize=22)

            ax1 = AxisGeom(figM[1, 1], title="(a) Mesh and boundary conditions")
            meshplot!(ax1, q4(Fb), V; color=(:white, 0.25), strokewidth=0.5, transparency=true)
            meshplot!(ax1, q4(Fb_fabric), V; color=:green, strokewidth=1.0)    # textile shell
            meshplot!(ax1, q4(Fb_top), V; color=:red, strokewidth=1.0)         # displaced end
            meshplot!(ax1, q4(Fb_bottom), V; color=:blue, strokewidth=1.0)     # fixed end

            ax2 = AxisGeom(figM[1, 2], title="(b) Deformed, λ = 1.6")
            hp = meshplot!(ax2, q4(Fb), VT[end]; strokewidth=0.5, color=UT_mag[end],
                           colormap=Reverse(:Spectral), colorrange=(0, maximum(ut_mag_max)))
            Colorbar(figM[1, 3], hp.plots[1], label="Displacement magnitude [mm]")

            ax1.yticklabelsvisible = false; ax1.yticksvisible = false
            ax2.yticklabelsvisible = false; ax2.yticksvisible = false

            name = replace(fileNames[simCase], "Liner_charts_DC(" => "", ").csv" => "")
            save(joinpath(outDir, "FE_model_$(name).png"), figM; px_per_unit=4)
        end
        # #######
        # ## Visualization
        # fig = Figure(size=(800, 800))
        # stepStart = incRange[end]
        # ax1 = AxisGeom(fig[1, 1], title="Step: $stepStart", limits=(min_p[1], max_p[1], min_p[2], max_p[2], min_p[3], max_p[3]))
        # hp1 = meshplot!(ax1, Fb, VT[end]; strokewidth=2, color=UT_mag[end], transparency=false, colormap=Reverse(:Spectral), colorrange=(0, maximum(ut_mag_max)))
        # Colorbar(fig[1, 2], hp1.plots[1], label="Displacement magnitude [mm]")

        # ax2 = Axis(fig[1, 3], title="Step: $stepStart", aspect=AxisAspect(1), xlabel="Displacement [mm]", ylabel="Force [N]")
        # hlp1 = lines!(ax2, U_exp, F_exp, color=:black, linewidth=5)
        # hlp2 = lines!(ax2, Uz_curve, Fz_curve, color=:red, linewidth=2)
            
        # hSlider = Slider(fig[2, 1], range=incRange, startvalue=stepStart, linewidth=30)
        # on(hSlider.value) do stepIndex
        #     hp1[1] = GeometryBasics.Mesh(VT[stepIndex+1], Fb)
        #     hp1.color = UT_mag[stepIndex+1]
        #     ax1.title = "Step: $stepIndex"
        # end

        # slidercontrol(hSlider, ax1)

        # screen = display(GLMakie.Screen(), fig)
        # GLMakie.set_title!(screen, "FEBio example")
    end
    global iterationCount += 1 
    return e_sim_vector
end

## Run

x_tol = 1e-4 # Parameter tolerance
f_tol = 1e-3 # Function tolerance
max_number_iterations = 30

if runMode == :identify
    W = optimize(objectiveFunction, x0, LevenbergMarquardt(); x_tol=x_tol, f_tol=f_tol, iterations=max_number_iterations)
    println(W)                                   # Status, iterations and final objective
    x_opt = W.minimizer
    xb_opt = boxConstrain(x_opt, LB, UB, MB, SB) # Identified parameters
    println("Identified parameters [c, ξ₁, ξ₂, β₁, β₂]: ", xb_opt)
    e = objectiveFunction(x_opt)                 # Final simulation, redraws the plot at xb_opt
else
    e = objectiveFunction(x0)                    # Prediction with x_identified
end

nPts = 20 # Residuals per specimen (numTimeSteps)
for (k, i) in enumerate(simSet)
    ek = e[(k-1)*nPts+1 : k*nPts]
    @printf("%s: RMSE = %.3f N\n", fileNames[i], sqrt(sum(abs2, ek)/nPts))
end
println("Sum of squared residuals: ", sum(abs2, e))

runTag = join([replace(fileNames[i], "Liner_charts_DC(" => "", ").csv" => "") for i in simSet], "_")
ax_graphs.title = ""
save(joinpath(outDir, "force_displacement_$(runMode)_$(runTag).png"), fig1; px_per_unit=4)

## Force Stretch Graph
using Printf
w = 35.0
function curve(i)
    λ = 1 .+ data.displacement[i] ./ data.L0[i]
    P = 1000 .* data.force[i] ./ (w * mean(data.thickness[i]))   # kPa
    keep = λ .<= 1.6
    return λ[keep], P[keep]
end

orient = [5, 6, 7, 8, 9, 10, 1]                  # A0, A15–A75, T1
labelsO = ["0°", "15°", "30°", "45°", "60°", "75°", "90°"]
thick  = [1, 2, 3, 4]                            # T1, T3, T4, T5
namesT = ["T1", "T3", "T4", "T5"]

fig = Figure(size=(1000, 450), fontsize=20)
axA = Axis(fig[1, 1], title="(a) Orientation set", xlabel="Nominal stretch, λ", ylabel="Nominal stress, P (kPa)")
axB = Axis(fig[1, 2], title="(b) Thickness set, γ = 90°", xlabel="Nominal stretch, λ")
linkyaxes!(axA, axB)

cO = cgrad(:viridis, length(orient), categorical=true)
for (j, i) in enumerate(orient)
    λ, P = curve(i)
    lines!(axA, λ, P, color=cO[j], linewidth=(i in (1, 5) ? 4 : 2), label=labelsO[j])  # A0 and T1 thicker
end
cT = cgrad(:viridis, length(thick), categorical=true)
for (j, i) in enumerate(thick)
    λ, P = curve(i)
    lines!(axB, λ, P, color=cT[j], linewidth=3, label=@sprintf("%s, %.2f mm", namesT[j], mean(data.thickness[i])))
end
axislegend(axA, position=:lt); axislegend(axB, position=:lt)
save(joinpath(outDir, "ForceStretch.png"), fig; px_per_unit=4)