%% change some reation settings here if necessary when debugging

Te(:)=p.T;
min_change_ratio = 1;
%%
init(); % Initialize variables
stepp = 2;
dt = 1e-4;
dt2 = dt;
while conversion <= 99 % Stop calculation when the conversion rate reaches 99%
    %% calculate gas transport
    [gp] = UpdatePoconductancePoiseuille(p, Nt, rthroat,NT,At,L_throat,Tt,Lt);
    C = zeros(NP,1);
    for i = 1:NP
        C(i) = (Vpore(i).*p.MCO2)./(8.3145.*Tpore(i));
    end
    gp = 1.*gp;
    for i = 1:Np

        k_a(i) = p.MCO2*kco2(i) .* SpecificArea(i).* VCaCO3atpore(i)/equlibriumCO2Pressure(Tpore(i)).*dt;
        k_b(i) = p.MCO2*kco2(i) .* SpecificArea(i).* VCaCO3atpore(i).*dt;
    end
    for i = 1:Np
        k_r_a(i) = p.MCO2*k_r(i) .* SpecificArea(i).* VCaOatpore(i)/equlibriumCO2Pressure(Tpore(i)).*dt;
        k_r_b(i) = p.MCO2*k_r(i) .* SpecificArea(i).* VCaOatpore(i).*dt;
    end
    boundary_throat_ids = NT-p.Nsurf+1:NT;
    A = sparse(NP, NP,7*NP);
    b = zeros(NP, 1);

    for i = 1:NP
        numnp = pnpnum(i);
        ai = 0;
        if i<=Np
            bi = k_b(i) + k_r_b(i) + (C(i) - k_a(i) - k_r_a(i)) .* P_CO2(i);
        else
            bi = C(i).*P_CO2(i);
        end
        for j = 1:numnp
            neighbor = nonzeros(pnp(i,j));
            throats_connected = nonzeros(pnt(i, j));
            gij = gp(pnt(i,j));

            if ismember(throats_connected, boundary_throat_ids)
                bi = bi + gij * 0;
                ai = ai + gij.*dt;
            else
                A(i, neighbor) = A(i, neighbor) - gij.*dt;
                ai = ai + gij.*dt;
            end
        end
        A(i, i) = C(i) + ai;
        b(i) = bi;
    end
    P_CO2 = A \ b;
    record_pco2(:,stepp) = P_CO2;
    % P_CO2(:) = 0;
    %% Update reaction rate and some parameters
    Bi = zeros(Np,1);
    kco2 = zeros(Np,1); %Forward reaction rate constant [mol/m^2/s]
    k_r = zeros(Np,1);
    r_r = zeros(Np,1);
    rco2 = zeros(Np,1);
    SpecificArea = zeros(Np,1);
    SurfaceArea = zeros(Np,1);
    %% update active and inactive throat
    % forward reaction
    mask = (P_CO2(1:Np) < equlibriumCO2Pressure(Tpore(1:Np))) ...    % pressure‐restrict
        & (Tpore(1:Np) >= 600);           % temperature‐restrict
    Pore_CaCO3remain = [];
    for i = 1:EN
        if VCaCO3(i)>0
            neighbors = nonzeros(enp(i,:));
            Pore_CaCO3remain = [Pore_CaCO3remain; neighbors];
        end
    end
    Pore_CaCO3remain = unique(Pore_CaCO3remain);
    % Find indices that satisfy all three
    ActiveP = find(mask);
    ActiveP = intersect(ActiveP, Pore_CaCO3remain);
    num_ActiveP(stepp, 1) = length(ActiveP);
    % backwarf reaction------------------------------------------------
    maskReverse  = (P_CO2(1:Np) >= equlibriumCO2Pressure(Tpore(1:Np))) ...
        & (Tpore(1:Np) <= 1200);
    Pore_CaOremain = [];
    for i = 1:EN
        if VCaO(i)>0
            neighbors = nonzeros(enp(i,:));
            Pore_CaOremain = [Pore_CaOremain; neighbors];
        end
    end

    Pore_CaOremain = unique(Pore_CaOremain);
    InactiveP = find(maskReverse );
    InactiveP = intersect(InactiveP, Pore_CaOremain);
    num_InactiveP(stepp, 1) = length(InactiveP);
    %calculation the surface converge of CaCO3 and CaO in throat
    for nj = 1:Nt
        if any(tne(nj,:)) 
            throat_fraction_CaCO3(nj) = fast_mean(mf_CaCO3(nonzeros(tne(nj,:))));
            throat_fraction_CaO(nj) = fast_mean(mf_CaO(nonzeros(tne(nj,:))));
        else
            throat_fraction_CaCO3(nj) = 0; 
            throat_fraction_CaO(nj) = 0;
        end
    end    
    %% calculate reaction rate
    VCaCO3atpore = zeros(Np, 1);
    VCaOatpore   = zeros(Np, 1);
    for ei = 1:EN  
        connected_pores = nonzeros(enp(ei, :));  
        num_pores = length(connected_pores);

        for pi = 1:num_pores
            pore_id = connected_pores(pi);
            VCaCO3atpore(pore_id) = VCaCO3atpore(pore_id) + VCaCO3(ei) / num_pores;
            VCaOatpore(pore_id)   = VCaOatpore(pore_id)   + VCaO(ei)   / num_pores;
        end
    end
    k_0 = 5 * 10^(4); % prefactor

    if ~isempty(ActiveP)
        for ni = 1:length(ActiveP)
            RActiveP=ActiveP(ni);
            CNE=nonzeros(pne(RActiveP,:));
            CNT=nonzeros(pnt(RActiveP,:));
            CNT=CNT(ismember(CNT,1:Nt));

            layer_index = ceil(RActiveP/p.Nsurf);
            coeff = V_normalized(layer_index);
            SurfaceArea(RActiveP) = sum((2.*3.14*rthroat(CNT).*L_throat(CNT).*throat_fraction_CaCO3(CNT))./2) * coeff;

            if ismember(RActiveP, SurfacePore) 
               % SurfaceArea(RActiveP) = sum(L_element(CNE).^2.*mf_CaCO3(CNE))/4 * coeff;
               SurfaceArea(RActiveP) = SurfaceArea(RActiveP) + sum(L_element(CNE).^2.*mf_CaCO3(CNE))/4 * coeff;
            end
            % SpecificArea(RActiveP) = SurfaceArea(RActiveP)./(VCaCO3atpore(RActiveP) + VCaOatpore(RActiveP)); 
            SpecificArea(RActiveP) = SurfaceArea(RActiveP)./(VCaCO3atpore(RActiveP)); 
        end
        kco2(ActiveP,1) = k_0 .* exp(-132000 ./ (8.314*Tpore(ActiveP))); % [Kmol/m^2/s]
        rco2(ActiveP,1) = kco2(ActiveP) .* SpecificArea(ActiveP) .* ...
            ( 1 - ( P_CO2(ActiveP) ./ equlibriumCO2Pressure(Tpore(ActiveP)) ) ); %Forward reaction rate [Kmol/m^3/s]
        rco2(rco2<0) = 0;
    end

    if ~isempty(InactiveP)
         for ni = 1:length(InactiveP)
            RInactiveP=InactiveP(ni);
            CNE=nonzeros(pne(RInactiveP,:));
            CNT=nonzeros(pnt(RInactiveP,:));
            CNT=CNT(ismember(CNT,1:Nt));

            layer_index = ceil(RInactiveP/p.Nsurf);
            coeff = V_final(layer_index);
            % SurfaceArea(RInactiveP) = sum((2.*3.14*rthroat(CNT).*L_throat(CNT))./2)  * coeff;
            SurfaceArea(RInactiveP) = sum((2.*3.14*rthroat(CNT).*L_throat(CNT).*throat_fraction_CaO(CNT))./2)  * coeff;

            if ismember(RInactiveP, SurfacePore) 
               % SurfaceArea(RInactiveP) = sum(L_element(CNE).^2.*mf_CaO(CNE))/4  * coeff;  
               SurfaceArea(RInactiveP) = SurfaceArea(RInactiveP) + sum(L_element(CNE).^2.*mf_CaO(CNE))/4  * coeff;  
            end

            % SpecificArea(RInactiveP)= SurfaceArea(RInactiveP)./(VCaCO3atpore(RInactiveP) + VCaOatpore(RInactiveP)); 
            SpecificArea(RInactiveP)= SurfaceArea(RInactiveP)./VCaOatpore(RInactiveP); 
          end
        k_r(InactiveP,1) = k_0 .* exp(-120000 ./ (8.314*Tpore(InactiveP))); % [mol/m^2/s]
        % k_r(:) = 0;
        r_r(InactiveP,1) = k_r(InactiveP) .* SpecificArea(InactiveP) .* ...
            ( ( P_CO2(InactiveP) ./ equlibriumCO2Pressure(Tpore(InactiveP)) -1 ) ); %Backward reaction rate [mol/m^3/s]
        r_r(r_r<0) = 0;
    end
    
    %% Calculate mass/volume change based on the reaction
    dm_CaCO3_pore_forward = zeros(Np,1);
    dm_CaO_pore_forward = zeros(Np,1);
    dm_CaCO3_solid_forward = zeros(EN,1);
    dm_CaO_solid_forward = zeros(EN,1);
    dm_CaCO3_pore_backward = zeros(Np,1);
    dm_CaO_pore_backward = zeros(Np,1);
    dm_CaCO3_solid_backward = zeros(EN,1);
    dm_CaO_solid_backward = zeros(EN,1);
    dV_solid_forward = zeros(EN,1);
    dV_solid_backward = zeros(EN,1);
    if ~isempty(ActiveP)
        for ni=1:length(ActiveP)
            RActiveP=ActiveP(ni);
            CNE=nonzeros(pne(RActiveP,:));
            nCNE = length(CNE);
            dm_CaCO3_pore_forward(RActiveP) = VCaCO3atpore(RActiveP) .* (p.MCaCO3 * rco2(RActiveP) * dt); % dm is unsigned, and the same applies to the following
            dm_CaO_pore_forward(RActiveP) = VCaCO3atpore(RActiveP) .* (p.MCaO * rco2(RActiveP) * dt); % Note that this should not V_throat_CaO
            for j = 1:nCNE
                e = CNE(j);
                dm_CaCO3_solid_forward(e) = dm_CaCO3_solid_forward(e) + dm_CaCO3_pore_forward(RActiveP) / nCNE;
                dm_CaO_solid_forward(e)   = dm_CaO_solid_forward(e)   + dm_CaO_pore_forward(RActiveP)   / nCNE;
                dV_solid_forward(e) = dm_CaO_solid_forward(e) / p.RhoCaO - dm_CaCO3_solid_forward(e) / p.RhoCaCO3; % signed
            end
        end
    end

    if ~isempty(InactiveP)
        for ni=1:length(InactiveP)
            RinctiveP=InactiveP(ni);
            CNE=nonzeros(pne(RinctiveP,:));
            nCNE = length(CNE);
            dm_CaCO3_pore_backward(RinctiveP) = VCaOatpore(RinctiveP) .* (p.MCaCO3 * r_r(RinctiveP) * dt); % dm is unsigned, and the same applies to the following
            dm_CaO_pore_backward(RinctiveP) = VCaOatpore(RinctiveP) .* (p.MCaO * r_r(RinctiveP) * dt); % Note that this should not V_throat_CaO
            for j = 1:nCNE
                e = CNE(j);
                dm_CaCO3_solid_backward(e) = dm_CaCO3_solid_backward(e) + dm_CaCO3_pore_backward(RinctiveP) / nCNE;
                dm_CaO_solid_backward(e)   = dm_CaO_solid_backward(e)   + dm_CaO_pore_backward(RinctiveP)   / nCNE;
                dV_solid_backward(e) = dm_CaCO3_solid_backward(e) / p.RhoCaCO3 - dm_CaO_solid_backward(e) / p.RhoCaO; % signed
            end
        end
    end

    % Update pore parameters

    % Update solid element parameters based on throat parameters
    mCaCO3 = mCaCO3 - dm_CaCO3_solid_forward + dm_CaCO3_solid_backward;
    mCaCO3(mCaCO3<0) = 0;
    mCaO = mCaO + dm_CaO_solid_forward - dm_CaO_solid_backward;
    mCaO(mCaO<0) = 0;
    VCaCO3 = mCaCO3./p.RhoCaCO3;
    VCaCO3(VCaCO3<1e-16) = 0;
    VCaO = mCaO./p.RhoCaO;
    VCaO(VCaO<0) = 0;
    Vtotal = VCaCO3 + VCaO;
    L_element = Vtotal.^(1/3); % Solid element characteristic length


    
    % 寻找反应位点
% reaction_speed = zeros(size(VCaCO3_initial));
% reaction_speed = dm_CaCO3_solid_forward ./ VCaCO3_initial;
% [~, idx_sorted] = sort(reaction_speed, 'descend'); % 从大到小排序
% idx_top = idx_sorted(1:p.Nsurf);                   % 取最大 p.Nsurf 个的索引
% 
% % [~, idx_top25] = maxk(dm_CaCO3_solid_forward, 25);
% % 
% % fastest_en = union(idx_top, idx_top25);
% fastest_en = zeros(size(VCaCO3_initial));  % 初始化全 0
% fastest_en(idx_top) = 1;                   % 将最大值位置置为 1

% === 以 dm_CaCO3_solid_forward 的累计贡献达到 95% 为准，选反应位点 ===
dm_ratio = dm_CaCO3_solid_forward ./ VCaCO3_initial;                    % 拉直为列向量
[dm_sorted, idx_sorted] = sort(dm_ratio, 'descend');     % 降序排列（保留原始线性索引）

total_dm  = sum(dm_sorted);                        % 总和
target_dm = 0.97 * total_dm;                       % 95% 目标

cs = cumsum(dm_sorted);                            % 累计和
k = find(cs >= target_dm, 1, 'first');             % 最小k使累计和达到95%

if isempty(k)                                      % 处理全零等极端情况
    idx_selected = []; 
else
    idx_selected = idx_sorted(1:k);                % 选中的原始线性索引
end

% 生成 0/1 掩码（与 VCaCO3_initial 尺寸一致）
fastest_en = zeros(size(VCaCO3_initial));          % 0/1 数组
fastest_en(idx_selected) = 1;                      % 选中位置置 1
    

    





for et = 1:Nt
    CNE=nonzeros(tne(et,:)); 
    L_throat(et) = sum(L_element(CNE))/length(CNE); 
end




    mtot = mCaCO3 + mCaO;
    mf_CaCO3 = mCaCO3 ./ mtot;
    mf_CaO = mCaO ./ mtot;
    localdensity = mtot ./ Vtotal;
    %% Calculate throat radius change and update throat radius
    %     dV_solid = - (dV_solid_forward + dV_solid_backward);
    % %     if any(dV_solid < 0)
    % %         r_1 = rthroat_old;
    % %         r_2 = rthroat;
    % %     break
    % %     end
    % 
    %     % dV_throat = - (dV_throat_forward + dV_throat_back); % This should be a plus sign
    %     dV_throat = zeros(Nt, 1);
    %     rthroat_old = rthroat;
    %     for e = 1:EN
    %         connected_throats = nonzeros(ent(e, :));  % 
    %         n_throats = length(connected_throats);
    %         for k = 1:n_throats
    %             t = connected_throats(k);
    %             dV_throat(t) = dV_throat(t) + dV_solid(e) / n_throats;
    %         end
    %     end    
    %     r_new_squared = rthroat.^2 + dV_throat ./ (pi * p.L); %
    %     rthroat = sqrt(max(r_new_squared, 0)); % If less than zero, set to 0
    %     rthroat_change_ratio = rthroat ./ rthroat_old;
    
    
    dV_pore_forward = dm_CaO_pore_forward / p.RhoCaO - dm_CaCO3_pore_forward / p.RhoCaCO3;
    dV_pore_backward = dm_CaCO3_pore_backward / p.RhoCaCO3 - dm_CaO_pore_backward / p.RhoCaO; % signed
    % dV_pore_backward = 0;
    dV_pore = - (dV_pore_forward + dV_pore_backward);
    
    dV_throat = zeros(Nt, 1);
    rthroat_old = rthroat;
    for pore = 1:Np
        connected_throats = nonzeros(pnt(pore, :));
        connected_throats = connected_throats( connected_throats <= Nt);
    
    %     connected_throats = intersect(connected_throats, find(rthroat > 0)); % 半径等于0的喉道不再参与反应
    
        n_throats = length(connected_throats);
    
        for k = 1:n_throats
            t = connected_throats(k);
            if dV_pore(pore) < 0
                    r_local = rthroat(connected_throats);
            
                    % 找最小的4个通道半径对应的索引（若少于4个则全部用上）
                    n_share = min(6, numel(r_local));
                    [~, idx_sort] = sort(r_local);
                    idx_top4 = idx_sort(1:n_share); % 最小的前n_share个索引
            
                    t_selected = connected_throats(idx_top4); % 对应的喉道编号
            
                    % 平均分配体积变化
                    dV_share = dV_pore(pore) / n_share;
                    dV_throat(t_selected) = dV_throat(t_selected) + dV_share;
        
                else
                    dV_throat(t) = dV_throat(t) + dV_pore(pore) / n_throats;
            end
            % dV_throat(t) = dV_throat(t) + dV_pore(pore) / n_throats;
        end
    
    end
    
    % r_new_squared = rthroat.^2 + dV_throat ./ (pi * p.L); %
    r_new_squared = rthroat.^2 + dV_throat ./ (pi * L_throat);
    rthroat = sqrt(max(r_new_squared, 0)); % If less than zero, set to 0
    rthroat_change_ratio = rthroat ./ rthroat_old;
    
    min_change_ratio = min(min(rthroat_change_ratio), min_change_ratio);
    
    
   
    % Update pore volume
    At(1:Nt) = pi * rthroat .* rthroat;
    V_throat_void(1:Nt) = At(1:Nt) .* L_throat(1:Nt);

    for i = 1:NP
        Vpore(i, 1) = sum(V_throat_void(nonzeros(pnt(i,:)))) / 2; % The pore volume is defined as half the volume of the connected throat
    end



    for layer = 1:p.Nk-1
        layer_pore = (layer-1)*p.Ni*p.Nj+1:layer*p.Ni*p.Nj;
        layer_solid = (layer-1)*p.Ni*p.Nj+1:layer*p.Ni*p.Nj;
        layer_throat = [];
        for pore = layer_pore
            nt = nonzeros(pnt(pore,:));
            layer_throat = [layer_throat nt];
        end
        layer_throat = unique(layer_throat);
        if layer > 1
            layer_throat = setdiff(layer_throat, layer_throat1);
        end
        Vt1 = sum(V_throat_void(layer_throat, 1));
        Vs1 = sum(Vtotal(layer_solid, 1));
        local_porosity(stepp, layer) = Vt1 / (Vs1 + Vt1);
        layer_throat1 = layer_throat;
        % disp(length(layer_throat1));
    end

    for layer = 1:p.Nk-1
        layer_EN = (layer-1)*p.Ni*p.Nj+1:layer*p.Ni*p.Nj;
        VCaCO3_initial_layer = sum(VCaCO3_initial(layer_EN));
        layer_conversion(stepp, layer) = (1 - ((sum(VCaCO3(layer_EN))) / VCaCO3_initial_layer)) * 100; 
    end
    %% Update Temperature
    updateTemperature(); % comment this line for constant temperature reaction
    %% store data for every conversion index
    % if stepp==1000
    %     pause
    % end
    
    conversion(stepp) = (1 - ((sum(VCaCO3)) / VCaCO3_initial_tot)) * 100; %#ok<SAGROW>
    porosity = sum(V_throat_void(1:Nt)) / (sum(V_throat_void(1:Nt)) + sum(Vtotal));
    record_porosity(stepp,1) = porosity;

    for i = 1:length(conversion_thresholds)
        if conversion_record(i) == 0 && conversion(stepp) >= conversion_thresholds(i) % If the current conversion reaches a threshold, save the current data
            disp(conversion_thresholds(i));
%             disp(min_change_ratio);
            
            P_CO2_result(:, i) = P_CO2; % Save pressure value
            rthroat_result(:,i) = rthroat;
            Tpore_result(:,i) = Tpore;
            porosity_result(:,i) = porosity;
            VCaCO3_result(:, i) = VCaCO3;
            Te_result(:,i) = Te;
            ActiveP_record{i} = ActiveP;
            InactiveP_record{i} = InactiveP;
            reaction_front_en(:, i) = fastest_en;       % 对应的值
            conversion_record(i) = 1; % Mark as processed
        end
    end

    stepp = stepp + 1;


end