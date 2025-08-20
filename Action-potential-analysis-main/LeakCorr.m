function [CorrectLeak]=LeakCorr(Data,PtStart,PtEnd,Rm,Voltage)
% Correct Voltage clamp leak current
CorrectLeak=Data;
CorrectLeak(PtStart:PtEnd)=Data(PtStart:PtEnd)-1000*(Voltage/Rm);
end