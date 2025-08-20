function [NewResults] = SumTableVClamp(ResultsTable,OldResults)
% Summarize results for Export for VClamp Data
if size(OldResults,1)==0
    OldResults{1,1}='Cell Name';
    OldResults{1,2}='Membrane Resistance (MOhm)';
    OldResults{1,3}='Holding Current at Vhold (pA)';
    OldResults{1,4}='SS K Current at V close to +60mV (pA)';
    OldResults{1,5}='Peak Na Current Absolute Value (pA)';
end
NewResults=cell(1,5);
% Name of cell
NewResults{1,1}=ResultsTable{1,1};
% Membrane Resistance
NewResults{1,2}=ResultsTable{1,3};
% Holding Current at Vhold
DataIhold=cell2mat(ResultsTable{1,4}(2:end,1));
NewResults{1,3}=mean(DataIhold);
% SS K Current at V at +60mV
SSKCurrent=ResultsTable{1,4}{end,2};
NewResults{1,4}=SSKCurrent;
% Max Na Current Abs Value
DataPeakNa=cell2mat(ResultsTable{1,5}(2:end,1));
NewResults{1,5}=abs(min(DataPeakNa));
NewResults=[OldResults;NewResults];
end