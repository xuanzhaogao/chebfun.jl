module ChebfunPlotsExt

using LinearAlgebra
using Printf
import PlotUtils
import RecipesBase
import Base: fill, get

import Chebfun: ChebAxes, TreeVarPlot, area, arrowplot, cheb2logo, chebellipseplot,
    chebfun_parsePlotStyle, chebpolyplot, chebsnake, chebsnake2, comet,
    comet3, contour, contour3, contour3Data, contourData, contourf, coreplot,
    coreplotData, cylinder, explain, fillplot, hold, ishold, isosurface, isosurfaceData,
    loglog, mesh, movie, phaseplot, pivotplot, pivotplotData, plot, plot3,
    plotData, plotcoeffs, plotcoeffs2, plotcoeffs2Data, plotcoeffsData, plotregion,
    plotregionData, quantumstates, quiver, quiver3, quiver3Data, quiverData, scan,
    scanData, semilogx, semilogy, slice, sliceData,
    spherefun_plotEarth, spy, surf, surfData, surface, surfaceData, surfc,
    treeVar_plotTree, waterfall, waterfallData, _cheblogo_plot, _quantumstates_plot,
    _scribble2_plot

using Chebfun: ADChebfun, AbstractChebMatrix, AbstractChebfun, BallFun, BallFunv, BndFun,
    ChebFun, ChebFun2, ChebFun2v, ChebFun3, ChebFun3t, ChebFun3v, ChebOp, ChebopPref,
    ChebTech, ChebTech2, ClassicFun, DeltaFun, DiskFun, DiskFunv, Fun, LinBlock,
    LinOp, MStruct, OneFun, OpDiscretization, Quasimatrix, SeparableApprox,
    SingFun, SphereFun, SphereFunv, TreeVar, TrigTech, UnbndFun, VecOp, _SANum
using Chebfun: bary, blockSizes, cart2pol, cdr, cheb2cell, cheb_error, cheb_warn,
    chebcoeffs, chebcolloc2, chebfun, chebfun2, chebfunpref, chebfuneps, chebmatrix,
    chebmatrix_mergeDomains, cheboppref, chebpoly, chebpts, coeffs2, coeffs2vals,
    coeffs3, deltafun_mergeColumns, domain, domainCheck, evalop, extractColumns,
    fdpow, feval, fevalm, fliplr, floatmat, getfield_default, horzcat,
    iscolat, isfield, isnumeric_op, linop, linspace, ltoh, macos, mat2cell, matrix,
    mexp, mfindmin, minandmax, minandmax2, mlog, mmax, mmaximum, mmin, mminimum,
    mnorm, mpower, mround, msqrt, mtrue, munique, num2cell,
    numColumns, numel, overlap, pivots, points, polyfit, prolong, quasi2cheb, quasimatrix,
    restrict, roots, rowmat, sample, simplify, simplifyDeltas, singfun, std, techPref,
    treeVar_toFirstOrder, trigpts,
    tucker, vals2coeffs, vertcat, vscale, warning_off
using Chebfun: _adchebfun_isnumeric, _ballfun_isnum, _ballfun_streqi,
    _c2v_contourlines, _c3as3, _c3meshgrid, _c3ndgrid, _c3streq, _c3tech,
    _calc_colmat, _calc_isempty, _calc_numel, _chebfun2_contourc, _cm_size,
    _diskfun_cart2pol, _isemptyval, _quantumstates, _sa_asmat, _sa_isnumericarg, _sa_meshgrid,
    _sa_streq, _spherefun_sph2cart, _treeVar_fmt, _treeVar_isstruct

include("types.jl")
include("graphics.jl")
include("graphics2.jl")
include("parsePlotStyle.jl")
include("plotdata/tech.jl")
include("plotdata/singfun.jl")
include("plotdata/classicfun.jl")
include("plotdata/deltafun.jl")
include("plotData.jl")
include("plotData3.jl")
include("area.jl")
include("plot.jl")
include("techplot.jl")
include("plotregionData.jl")
include("misc.jl")
include("surf.jl")
include("toplevel.jl")
include("explain.jl")
include("classes.jl")
include("linop.jl")
include("chebfun2/plotdata.jl")
include("chebfun2/chebfun2v.jl")
include("chebfun3/plotdata.jl")
include("chebfun3/chebfun3v.jl")
include("chebfun3/chebfun3t.jl")
include("diskfun/plotdata.jl")
include("diskfun/graphics.jl")
include("spherefun/plotdata.jl")
include("spherefun/spherefunv.jl")
include("spherefun/parula.jl")
include("spherefun/graphics.jl")
include("ballfun/plotdata.jl")
include("ballfun/recipes.jl")
include("ballfun/plotting.jl")
include("chebop/treevar.jl")
include("chebop/display.jl")
include("chebop/quantumstates.jl")
include("recipes.jl")

end # module
