function [NewResults] = SumTableCurrClamp(ResultsTable,OldResults)
% Summarize results for Export for VClamp Data
if size(OldResults,1)==0
    OldResults{1,1}='Cell Name';
    OldResults{1,2}='Threshold Current (pA)';
    OldResults{1,3}='Amplitude of first AP (mV)';
    OldResults{1,4}='Width at Half Peak of first AP (ms)';
    OldResults{1,5}='Max Diff dV/dt of first AP (mV/ms)';
    OldResults{1,6}='V Threshold of first AP (mV)';
    OldResults{1,7}='Input Output (nAPs vs current (pA)';
end

n_sweeps=size(ResultsTable,1);
I=1:n_sweeps;
str={'100 ms 10pA','500 ms 50pA', '500ms 100 pA'};
[Protocol,~] = listdlg('PromptString','Select Protocol:','ListString',str);
NewResults=cell(1,7);
% Name of cell
NewResults{1,1}=ResultsTable{1,4};
% Threshold Current
nAPs=cell2mat(ResultsTable(:,1));
ThresholdStep=find(nAPs>0,1);
% Carefull with protocol used (Choose protocol)
if Protocol==1
    NewResults{1,2}=10*(ThresholdStep-1)-20;
    Current=-20+(I-1)*10;
elseif Protocol==2
    NewResults{1,2}=50*(ThresholdStep-1)-50;
    Current=-50+(I-1)*50;
elseif Protocol==3
    NewResults{1,2}=100*(ThresholdStep-1);
    Current=(I-1)*100;
end
% Amplitude of first AP
NewResults{1,3}=ResultsTable{ThresholdStep,3}(1,1);
% Width at Half Peak of first AP
NewResults{1,4}=ResultsTable{ThresholdStep,3}(1,4);
% Max Diff dV/dt of first AP
NewResults{1,5}=ResultsTable{ThresholdStep,3}(1,5);
% V Threshold of first AP
NewResults{1,6}=ResultsTable{ThresholdStep,3}(1,3);
Current=Current.';
NewResults{1,7}=[nAPs Current];
NewResults=[OldResults;NewResults];
end