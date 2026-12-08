# ExtrapolationStudyMacros — three-study-v4

Extract this folder into the parent of the GPVM ExtrapolationStudyMacros directory,
replacing its old reporting files. This is a flat postprocessing bundle: the master
macro and every required companion are in the same directory.

Expected GPVM working directory:
/exp/mu2e/app/users/aboldy/AnaDir/RAYear1Mu2e/AnalysisCode/CPPCodeMacrosOutputs/ExtrapolationStudyMacros

At the top of analyzeExtrapolation.C:

    constexpr bool DO_FOIL_INTERSECTIONS = true;
    constexpr bool DO_TRACK_ENT_TIMING = true;
    constexpr bool DO_TRAJECTORY_LENGTH = true;

Only ProductionFoilTruthRecoMatch, TrackerEntranceTimeCompare and
TrajectoryLengthCompare are analyzed. No outdated comparison is accessed.

From this folder:

    root -l -b -q 'analyzeExtrapolation.C++("/actual/input.root")'

The log must begin with Extrapolation analysis [three-study-v4] and show the
compiled source path, working directory and enabled studies. If this marker is
absent, a different source copy is still being loaded. ++ forces recompilation.

PDFs go to Outputs/foil.pdf, Outputs/timing.pdf and Outputs/length.pdf.
The fifth function argument overrides the length default. Existing reports are
preserved; choose a fresh report name and PDF directory for another run.
Python: install requirements.txt, then python3 analyze_extrapolation.py input.root.

Verify transferred files on the GPVM with: sha256sum -c SHA256SUMS
