-- See SOURCE_CHECKS.md for the pinned version and commands.
import MIPRE

#print axioms MIPRE.Halting.toData_kleeneFix
#print axioms MIPRE.Halting.toData_kleeneProg
#print axioms MIPRE.Halting.toData_F_code
#print axioms MIPRE.Cost.toData_hardcode
#print axioms MIPRE.Cost.Data.parse_toBitsPost
#print axioms MIPRE.CL.CLFun.SupportedOn.factorOfPrefix_eval
#print axioms MIPRE.CL.CLFun.SupportedOn.mapOfPrefix_eval
#print axioms MIPRE.CL.CLFun.ExactlyOn.biUnion_factorAt
#print axioms MIPRE.Verifier.val_eq_of_rejects
#print axioms MIPRE.Verifier.val_congr
#print axioms MIPRE.Halting.wrapPoly_apply
#print axioms MIPRE.GapCompression.sound_tensor
#print axioms MIPRE.GapCompression.Sound
#print axioms MIPRE.Cost.evalWithin_isSome_iff
#print axioms MIPRE.Cost.haltingReduction_apply
#print axioms MIPRE.Halting.semL_spec
#print axioms MIPRE.Halting.Vhalt_eq_Vof

#check MIPRE.Repetition.tracialDensity
#check CommutingRepetition.TraciallyEmbeddableCorrelation.exists_tracialStrategy
#check MIPRE.Repetition.quantumValue_repeat_le
#check MIPRE.Cost.exists_semidecider
#check MIPRE.Halting.decBuild_apply
#check MIPRE.Halting.Vhalt_decider_cost
#check MIPRE.Halting.polyBounded_WZ
#check MIPRE.Halting.wrapCoreCost_le_WZ
#check MIPRE.CL.Sampler.runs_factor
#check MIPRE.CL.Sampler.runs_linear
#check MIPRE.CL.Sampler.runs_marginal
#check MIPRE.CL.Sampler.runs_dimension
#check MIPRE.CL.Sampler.cl_exactlyOn
#check MIPRE.GapCompression.sampler_time
#check MIPRE.GapCompression.output_rejects_long
