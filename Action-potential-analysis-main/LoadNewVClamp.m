function [ResultsArray] = LoadNewVClamp(Vm)
% Extract Data from VClamp Protocols
FileName=uigetfile('*.abf','Select the Clampex results file');
%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);

SplitFN=strsplit(FileName,'_');
% Make Analysis, store Data
ResultsArray=cell(1,6);
ResultsArray{1,1}=strjoin(SplitFN(1:3),'_');
ResultsArray{1,6}=Vm;
Voltage=MakeProtocolWave(Data,Vm);
ResultsArray{1,2}=Voltage;
Rm=MeasureRm(Voltage,Data,Sample_int,Vm);
ResultsArray{1,3}=Rm;

Stim_start=21.6;
Stim_end=71.6;


Base_st= Stim_start-17;
Base_end= Stim_start-2;
KMeas_st= 23.4+Stim_start;
KMeas_end= 38.4+Stim_start;
NaMeas_st= Stim_start+0.4;
NaMeas_end= Stim_start+3;
n_sweeps=size(Data,3);
PtStartLeak=round(Stim_start*1000/Sample_int);
PtEndLeak=round(Stim_end*1000/Sample_int);
for i=1:n_sweeps
    DataCorrLeak(:,1,i)=LeakCorr(Data(:,1,i),PtStartLeak,PtEndLeak,Rm,Voltage(i,1));
end
KCurr=Potassium_Test(DataCorrLeak,Sample_int,Base_st,Base_end,KMeas_st,KMeas_end);
ResultsArray{1,4}=KCurr;
NaCurr=Find_Min(DataCorrLeak,Sample_int,NaMeas_st,NaMeas_end);
ResultsArray{1,5}=NaCurr;

%ResultsTable=[ResultsTable; ResultsArray];

% Display Data
% Initialize variables
n_points=size(Data,1);
Time_ms=ones(n_points);
Pt=1:n_points;
Time_ms=Pt*Sample_int/1000;

% Set up Figures
FigureSweep=figure;
hold on;
FigureNaCurr=figure;
hold on;
FigureKCurr=figure;
hold on;
for i=1:n_sweeps
    figure(1);    
    plot(Time_ms,DataCorrLeak(:,1,i),'k',Time_ms,Data(:,1,i),'r');
    TimeMin=Time_ms(ResultsArray{1,5}{i+1,2});
    VmMin=ResultsArray{1,5}{i+1,1};
    plot(TimeMin,VmMin,'*k');
    figure(2);
    plot(ResultsArray{1,2}(i,1),ResultsArray{1,5}{i+1,1},'*b');
    figure(3);
    plot(ResultsArray{1,2}(i,1),ResultsArray{1,4}{i+1,2},'*r');
end
hold off;

end