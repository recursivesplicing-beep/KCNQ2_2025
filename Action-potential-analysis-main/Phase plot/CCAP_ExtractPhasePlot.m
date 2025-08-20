function [Peaks] = CCAP_ExtractPhasePlot()
%CCAP_ExtractPhasePlot()
%Use to display Ephys current clamp data, with a ms time base
%And Extract AP data for plotting phase plots
% Needs SingleAP_ExtractPhasePlot function
% It will only collect the first AP from the first
% stimulus that evokes an AP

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
    Breakcycle=0;
    [Amp,Locs]=findpeaks(Data(:,1,i),Time_ms,'MinPeakDistance',1,'MinPeakHeight',V_Min_PkAmpl,'MinPeakProminence',Min_Pk_Prom);

    n_APs=size(Amp,1);

    if n_APs>0

        for j=1:n_APs           
            LocSp=Locs(1,j);
            Peaks=SingleAP_ExtractPhasePlot(Data(:,1,i),Sample_int,LocSp,Time_ms,Int,Sm,Protocol);
            Breakcycle=1;
            break;
        end
 %      Results{i,3}=SpikeRes;
        if Breakcycle==1
            break;
        end
    end    

end

end