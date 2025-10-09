# RPC History Plots
History plots (or violin plots) codes for RPC HV Scans. 

The history plot (or "violin plots) can be done using  the historyPlotBarrel_2025.C macro. To run it you must do:

root -l 'historyPlotBarrel_2025.C("barrel")' - For the Barrel
root -l 'historyPlotBarrel_2025.C("endcap")' - For the Endcap or RE4

The blacklist I used in the previous history plots is "blacklist2022_fix.root", and the summary files (produced in the earlier stages of HV scan procedure)
are "barrel_summary2018_20xx.root" and "barrel_summary2018_20xx.root".

For reference of plots, please go to https://ealvesco.web.cern.ch/HVScan2025/. These are the history plots produced by this code, using the mentioned blacklist.

