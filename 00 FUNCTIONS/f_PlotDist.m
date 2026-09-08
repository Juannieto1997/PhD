function f_PlotDist(v_Data,c_Cat,v_Stim,v_Exp,v_Hi,v_cE,v_cF,v_cH)
% Separate Data in Categories
v_yE = v_Data(v_Stim); 
v_yF = v_Data(~v_Stim); 
% Define Colors 
%
v_uHi = unique(v_Hi);
v_ColorAll = repmat(v_cE,length(v_Data),1);
v_ColorAll(~v_Stim,:) = repmat(v_cF,length(v_yF),1);

for idxHi = 1:length(v_uHi)
    s_CurrHi = v_uHi(idxHi);
    v_CurrHi = v_Exp == s_CurrHi;
    v_ColorAll(v_CurrHi,:) = repmat(v_cH(idxHi,:),sum(v_CurrHi),1);
end 
v_cE = v_ColorAll(v_Stim,:);
v_cF = v_ColorAll(~v_Stim,:);

% Generate labels 
v_xE = repmat(c_Cat(1),length(v_yE),1);
v_xF = repmat(c_Cat(2),length(v_yF),1);
v_xAE = repmat(c_Cat(3),length(v_yE),1);
v_xAF = repmat(c_Cat(3),length(v_yF),1);
v_xA = repmat(c_Cat(3),length(v_Data),1);

% Plot Point  
swarmchart(v_xE,v_yE,[],v_cE,'filled');
hold on
swarmchart(v_xF,v_yF,[],v_cF,'filled');
swarmchart(v_xAE,v_yE,[],v_cE,'filled');
swarmchart(v_xAF,v_yF,[],v_cF,'filled');
% 
% %Plot Boxes 
% boxchart(v_xE,v_yE,'BoxFaceColor',[0,0,0]/256,'MarkerStyle','none','BoxFaceAlpha',0.7,'LineWidth',3);
% boxchart(v_xF,v_yF,'BoxFaceColor',[0,0,0]/256,'MarkerStyle','none','BoxFaceAlpha',0.7,'LineWidth',3);
% boxchart(v_xA,v_Data,'BoxFaceColor',[0,0,0]/256,'MarkerStyle','none','BoxFaceAlpha',0.7,'LineWidth',3);



