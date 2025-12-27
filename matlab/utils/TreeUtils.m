classdef TreeUtils
    properties
        TreeData
        K
        MaxLayer
        RootSmiles
        StartingMaterials
    end
    
    methods
        function obj = TreeUtils(json_file)
            fid = fopen(json_file,'r');
            raw = fread(fid,inf);
            str = char(raw');
            fclose(fid);
            data = jsondecode(str);
            obj.K = data.metadata.k;
            obj.MaxLayer = data.metadata.max_layer;
            obj.TreeData = data.tree_data;
            obj.RootSmiles = obj.TreeData{1}{1};
            if isfield(data.metadata, 'starting_materials')
                obj.StartingMaterials = string(data.metadata.starting_materials);
            else
                obj.StartingMaterials = string.empty;
            end
        end
        
        function indices = GetChildrenIndices(obj, index)
            [layer, offset] = obj.GetLayerAndOffset(index);
            if layer >= obj.MaxLayer - 1
                indices = [];
                return;
            end
            
            next_layer_start = (obj.K^(layer+1) - 1) / (obj.K - 1) + 1;
            if obj.K == 1
                next_layer_start = layer + 2;
            end
            
            child_start_offset = offset * obj.K;
            indices = [];
            
            for i = 0:obj.K-1
                child_idx = next_layer_start + child_start_offset + i;
                if child_idx <= length(obj.TreeData)
                    indices(end+1) = child_idx;
                end
            end
        end

        function [child_index, child_info] = GetChildInfoByIndex(obj, parent_index, path_choice)
            
            child_index = -1;
            child_info = {};
            
            children_indices = obj.GetChildrenIndices(parent_index);
            
            idx = path_choice + 1; 
            
            if isempty(children_indices) || idx > length(children_indices) || idx < 1
                return;
            end
            
            child_index = children_indices(idx);
            if child_index <= length(obj.TreeData)
                entry = obj.TreeData{child_index};
                child_info = {entry{1}, entry{2}, entry{3}};
            else
                child_index = -1; 
            end
        end
        
        function [layer, offset] = GetLayerAndOffset(obj, index)
            index0 = index - 1; 
            total = 0;
        
            for layer = 0:obj.MaxLayer-1
                num_nodes = obj.K^layer;
        
                if index0 < total + num_nodes
                    offset = index0 - total;
                    return;
                end
        
                total = total + num_nodes;
            end
        
            error('Index out of range!');
        end

        function avg_max = AvgMaxSimPerGroup(obj, next_smiles, sim)
            parts = split(next_smiles, '.');
            m = length(parts);
            if m == 0 || isempty(sim)
                avg_max = 0.0;
                return;
            end
            
            n = floor(length(sim) / m);
            if n == 0
                avg_max = 0.0;
                return;
            end
            
            max_values = zeros(m, 1);
            for i = 1:m
                start_idx = (i-1)*n + 1;
                end_idx = i*n;
                if end_idx <= length(sim)
                    max_values(i) = max(sim(start_idx:end_idx));
                else
                    max_values(i) = 0;
                end
            end
            
            avg_max = mean(max_values);
        end
        
        function [S1, S2] = ComputeS1S2_OriginalStyle(obj, path)
            
            logps = [];
            sims = [];
            current_index = 1;
            
            for i = 1:length(path)
                gene = path(i);
                
                [next_index, child_info] = obj.GetChildInfoByIndex(current_index, gene);
                
                if next_index == -1
                    break;
                end
                
                next_smiles = child_info{1};
                prob = child_info{2};
                similarity = child_info{3};
                
                log_prob = log(max(prob, 1e-12));
                logps(end+1) = log_prob;
                
                sim_val = obj.AvgMaxSimPerGroup(next_smiles, similarity);
                sims(end+1) = max(0, min(sim_val, 1));
                
                current_index = next_index;
            end
            
            if isempty(logps)
                S1 = 0.0;
                S2 = 1e6; 
            else
                S1 = mean(sims);
                S2 = mean(logps);
            end
        end
        
        function [S1, S2] = ComputeS1S2(obj, path, wp, ws)
            [S1_raw, S2_raw] = obj.ComputeS1S2_OriginalStyle(path);
            S1 = S1_raw * ws;
            S2 = S2_raw * wp;
        end
    end
end