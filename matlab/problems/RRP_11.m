classdef RRP_11 < PROBLEM
% <2025> <single> <integer/label> <none>
    properties
        WP = 1.0;
        WS = 1.0;
        Anneal = true;
        TreeObj
        StartingMaterials
    end
    
    methods
        function Setting(obj)
            obj.M = 1;
            classDir = fileparts(mfilename('fullpath'));
            repoRoot = fileparts(fileparts(classDir));
            treeFile = fullfile(repoRoot, 'trees', 'RRP11_tree.json');
            obj.TreeObj = TreeUtils(treeFile);
            obj.StartingMaterials = obj.TreeObj.StartingMaterials;
            obj.D = obj.TreeObj.MaxLayer - 1;
            obj.encoding = ones(1,obj.D);
            obj.lower = zeros(1,obj.D);
            obj.upper = ones(1,obj.D)*(obj.TreeObj.K-1);
        end
        
        function PopObj = CalObj(obj, PopDec)

            N = size(PopDec,1);
            PopObj = zeros(N,1);
            
            for i = 1:N
                path = round(PopDec(i,:));
                
                if obj.Anneal
                    t = obj.FE / max(1, obj.maxFE-1);
                    wp_now = (1-t)*obj.WP;
                    ws_now = (0.5+0.5*t)*obj.WS;
                else
                    wp_now = obj.WP;
                    ws_now = obj.WS;
                end
                
                decay_factor = 1 - 0.3*log(obj.FE/(obj.maxFE*0.2)+1e-12);
                
                [S1, S2] = obj.TreeObj.ComputeS1S2_OriginalStyle(path);
                
                raw_fx = -(wp_now * S2 + ws_now * S1);
                PopObj(i) = raw_fx * decay_factor;
            end
            % --- LOG: record per-generation best for plotting & reporting ---
            fx_hist = getappdata(0, 'fx_hist');            
            if isempty(fx_hist), fx_hist = []; end
            fx_hist(end+1,1) = min(PopObj);                
            setappdata(0, 'fx_hist', fx_hist);
            [genBestVal, idxBest] = min(PopObj);
            setappdata(0, 'best_val', genBestVal);         % best f(x)
            setappdata(0, 'best_dec', round(PopDec(idxBest,:)));  % corresponding path (int)
            % ----------------------------------------------------------------
        end
    end
end