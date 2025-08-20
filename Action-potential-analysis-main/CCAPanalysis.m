function [Results] = CCAPanalysis()
%CCAPanalysis(FileName)
%Use to display Ephys current clamp data, with a ms time base
%And Extract AP Properties for AP analysis
% Result is a cell Array with 3 columns, 1 row per sweep
% Needs SingleAPanalysis and Mean_Int_AvSpike functions


FileName=uigetfile('*.abf','Select the Clampex results file');

str={'long','short'};
[Protocol,~] = listdlg('PromptString','Select Protocol:','ListString',str);
%   Import Data from File Using Import Function
[Data, Sample_int] = abfload(FileName);
% Initialize variables

n_points=size(Data,1);
n_sweeps=size(Data, 3);
t=1:n_points;
Time_ms=t*Sample_int/1000;
Results=cell(n_sweeps,4);

% Set up Figures
FigureAll=figure;
hold on;
FigurePhase=figure;
hold on;

% Define Important Variables
if Protocol==1
% Baseline for 500 ms stimulation
    Start_Base=512;
    End_Base=612;
elseif Protocol==2
% Baseline for 100 ms stimulation
    Start_Base=93;
    End_Base=143;
end
% Threshold Action Potential Detection
V_Min_PkAmpl=0;
Min_Pk_Prom=30;
% Variables for Single Action Potential analysis
% Smoothing Factor (n_points)
Sm=7;
% Interval around Peak, increase if width is very large
Int=10;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for i=1:n_sweeps
    [Amp,Locs]=findpeaks(Data(:,1,i),Time_ms,'MinPeakDistance',1,'MinPeakHeight',V_Min_PkAmpl,'MinPeakProminence',Min_Pk_Prom);
    figure(1);
    plot(Time_ms,Data(:,1,i));
    plot(Locs,Amp,'+k');
    n_APs=size(Amp,1);
    Results{i,1}=n_APs;
    Baseline=Mean_Int_AvSpike(Data(:,1,i),Sample_int,Start_Base,End_Base,Locs);
    Results{i,2}=Baseline;
    if n_APs>0
       SpikeRes=zeros(n_APs,5);
        for j=1:n_APs           
            AmpSp=Amp(j,1);
            LocSp=Locs(1,j);
            SpikeRes(j,:)=SingleAPanalysis(Data(:,1,i),Sample_int,LocSp,Time_ms,Int,AmpSp,Baseline,Sm,Protocol);
        end
        Results{i,3}=SpikeRes;
    end    
    BasePlot=Time_ms;
    BasePlot(:)=NaN;
    BasePlot(Start_Base*1000/Sample_int:End_Base*1000/Sample_int)=Baseline;
    figure(1);
    plot(Time_ms,BasePlot);
end
SplitFN=strsplit(FileName,'_');
%CellName=SplitFN{1:3};
Results{1,4}=strjoin(SplitFN(1:3),'_');
end