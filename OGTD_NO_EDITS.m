% 1/1/2025 - Research - Andrew Dahm

clc
close all
clear all


FormTemperatureProfiles % Call Simulation Function


function [t, z, d, k, a, h, w, Th, Tc, N, Nc, Nh, m] = DefineSystemParameters % Parameter Definition Function

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% USER INPUTS
    m = 101; % Number of Fourier Series Terms (MUST BE ODD)
    Nc = 1; % Number of Stationary Cold-Side Layers
    N = 3; % Number of Oscillating Layers
    Nh = 1; % Number of Stationary Hot-Side Layers
    
    
    % Layer_# = [Thickness (m), Thermal Conductivity (W/mK), Thermal Diffusivity (m^2/s)]
    Layer_0 = [0.0025, 237, 0.000097];
    Layer_1 = [0.003 237, 0.000097];
    Layer_2 = [0.00023, 0.2, 0.01]; % 450*0.00023
    Layer_3 = [0.001, 8.8, 0.0000046];
    Layer_4 = [0.0025, 237, 0.000097];
    
    
    % Times = [Time 1 (s), Time 2 (s), Time 3 (s), Time 4 (s)]
    Times = [2.1875, 2.1875, 11.8125, 11.8125];

    
    % ThermalBoundaryConductances = [Cold-Side Thermal Boundary Conductance (W/m^2*K), Hot-Side Thermal Boundary Conductance (W/m^2*K)]
    ThermalBoundaryConductances = [376, 100];
  
    
    % Temps = [Cold-Side Temperature (K), Hot-Side Temperature (K)]
    Temps = [273.15+13.3, 273.15+30.0];
    
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%




    % Decode User Inputs:

    d=zeros(1,Nc+N+Nh); % Initialize Thickness Vector
    z=zeros(1,Nc+N+Nh); % Initialize Position Vector
    k=zeros(1,Nc+N+Nh); % Initialize Thermal Conductivity Vector
    a=zeros(1,Nc+N+Nh); % Initialize Thermal Diffusivity Vector
    for i=1:Nc+N+Nh
        Layer=eval(['Layer_' num2str(i-1)]);
        d(i)=Layer(1); % Thickness
        k(i)=Layer(2); % Thermal Conductivity
        a(i)=Layer(3); % Thermal Diffusivity
        if i<Nc+N+Nh
            z(i+1)=z(i)+d(i); % Position
        end
    end
    h=ThermalBoundaryConductances; % Thermal Boundary Conductance
    t=Times; % Transition Times
    w = 2*pi/t(4); % Fundamental Frequency
    Tc=Temps(1); % Cold-Side Temperature
    Th=Temps(2); % Hot-Side Temperature
    

end



function FormTemperatureProfiles

    % Define Knowns
    [t, z, d, k, a, h, w, Th, Tc, N, Nc, Nh, m] = DefineSystemParameters; % Define System Parameters

    C = CalculateConstants; % Call Function to Calculate Position and Time-Independent Constants For Complex Fourier Series Amplitudes

    CreatePlots % Generater Temperature Vs Time Plots
    
    function CreatePlots % Plot Function
        
        % Temperature vs Position at Different Times
        figure(1)
        hold on
        number_times=11; % User Input
        z_test=[];
        for i=1:Nc+N+Nh
            z_test=[z_test,linspace(z(i),z(i)+d(i),100)];
        end
        t_test=[linspace(0,t(4),number_times)];
        T_test=zeros(size(z_test,2),number_times);

        labels=[];
        for g=1:number_times
            for j=0:Nc+N+Nh-1
                for p=j*100+1:j*100+100
                    T_test(p,g)=real(T(j, z_test(p), t_test(g)));
                end
            end

            if t_test(g)<t(2)
                plot(z_test,T_test(:,g),'Color',[0,0,1])
            else
                plot(z_test,T_test(:,g),'Color',[1,0,0])
            end

            labels=[labels,string(append('Time = ', num2str(round(t_test(g),2)), ' s'))];
        end
        title('Temperature Profile in All Layers')
        xlabel('Position z [m]')
        ylabel('Temperature T [K]')
        legend(labels)

        hold off

        % Heat Flux vs Position at Different Times
        figure(2)
        hold on
        Q_test=zeros(size(z_test,2),number_times);
        for g=1:number_times
            for j=0:Nc+N+Nh-1
                for p=j*100+1:j*100+100
                    if p+1<=size(z_test,2)
                        Q_test(p,g)=-k(j+1)*(T_test(p+1,g)-T_test(p,g))/(z_test(p+1)-z_test(p));
                    end
                end
            end

            if t_test(g)<t(2)
                plot(z_test,Q_test(:,g),'Color',[0,0,1])
            else
                plot(z_test,Q_test(:,g),'Color',[1,0,0])
            end
        end
        title('Heat Flux Profile in All Layers')
        xlabel('Position z [m]')
        ylabel('Heat Flux [W/m^2]')
        legend(labels)

        hold off

        % Temperature Vs Time at the Top and Bottom of Each Layer
        figure(3)
        hold on
        size_T=200; % User Input
        t_test=linspace(0,9*t(4),size_T);
        T_test=zeros(size_T,Nc+N+Nh);
        for g=1:Nc+N+Nh
            for p=1:size_T
                T_test(p,g)=real(T(g-1, z(g), t_test(p)));
            end
            plot(t_test,T_test(:,g)-273.15*ones(size_T,1),'LineWidth',2)

            for p=1:size_T
                T_test(p,g)=real(T(g-1, z(g)+d(g), t_test(p)));
            end
            plot(t_test,T_test(:,g)-273.15*ones(size_T,1),'LineWidth',2)
        end
    
        title('Temperature vs Time for Different Positions in All Layers')
        xlabel('Time t [s]')
        ylabel('Temperature T [K]')
    
        hold off


        % Heat Flux Method 1
        figure(4)
        hold on
        layer=2;
        amount=400;
        position=z(layer+1)+d(layer+1)/2;
        t_test=linspace(0,4*t(4),amount);
        Q_test=zeros(1,amount);
        for i=1:amount-1
            Q_test(1,i)=-k(layer+1)*(real(T(layer, position+position/100, t_test(i)))-real(T(layer, position, t_test(i))))/(position/100);
        end
        Q_1=mean(Q_test);

        plot(t_test,Q_test)
        plot(t_test,Q_1*ones(1,amount))

        title(['Heat Flux vs Time at Position z = ' num2str(position) ' m, Layer ' num2str(layer)])
        xlabel('Time t [s]')
        ylabel('Heat Flux T [W/m^2]')

        hold off

        % Heat Flux Method 2
        C_n_0 = C((layer*2*m)+((m+1)/2));
        Q_2 = -k(layer+1)*real(C_n_0);

    end



    function C = CalculateConstants
        % N - Number of Oscillating Layers
        % m - Size of j Vector
        
        % Index of Summation:
        j = linspace(-(m-1)/2,(m-1)/2,m);
        j_prime = j;
        
        % Initiate Matrix and Vector
        A = zeros((Nc+Nh+N)*2*m);
        b = ones((Nc+Nh+N)*2*m, 1);
        
        % Define Isothermal Boundary Condition at Cold-Side Boundary (z = z0)
        % C = i
        % D = i+m
    
        % N+1+1 -> N+Nc+Nh (last hot layer) or N+Nc+1 (first hot layer)
        % N+1 -> N+(Nc-1)+Nh (last hot layer) or N+Nc (first hot layer)
        
        for i = 1:m
            
            if j(i)==0              % From eq (19)
                b(i)=Tc;
                A(i, i+m)=1;                                        % D_0_0
            elseif j(i)~=0          % From eq (20)
                b(i)=0;
                A(i, i)=1;                                          % C_0_j
                A(i, i+m)=exp(u(0,j(i))*d(1));                      % D_0_j
            end
        
        end
        % A(1:m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Define Isothermal Boundary Condition at Hot-Side Boundary (z = z_N+1 + d_N+1)
        hot_side_first_layer=(N+Nc)*2*m;
        hot_side_last_layer=(N+(Nc-1)+Nh)*2*m;
    
        cold_side_first_layer=0;
        cold_side_last_layer=(Nc-1)*2*m;
        
        for i = 1:m
            
            if j(i)==0              % From eq (21)
                b(i+m)=Th;
                A(i+m, i+hot_side_last_layer)=d(N+(Nc-1)+Nh+1);                                 % C_N+1_0
                A(i+m, i+m+hot_side_last_layer)=1;                                              % D_N+1_0
            elseif j(i)~=0          % From eq (22)
                b(i+m)=0;
                A(i+m, i+hot_side_last_layer)=exp(u(N+(Nc-1)+Nh,j(i))*d(N+(Nc-1)+Nh+1));        % C_N+1_j
                A(i+m, i+m+hot_side_last_layer)=1;                                              % D_N+1_j
            end
        
        end
        % A(m+1:m+m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Define Fourier Transformed Boundary Condition at Stationary-Oscillating Interface pt1 (z = z0 + d0)
        for i = 1:m
            
            if j(i)==0              % From eq (30)
                b(i+2*m)=0;
                A(i+2*m, i+cold_side_last_layer)=k(Nc);                                         % C_0_0
                A(i+2*m, i+cold_side_last_layer+2*m)=-1*k(Nc+1);                                % C_1_0
            elseif j(i)~=0          % From eq (32)
                b(i+2*m)=0;
                A(i+2*m, i+cold_side_last_layer)=gamma(Nc-1,j(i))*exp(u(Nc-1,j(i))*d(Nc));      % C_0_j
                A(i+2*m, i+cold_side_last_layer+m)=-1*gamma(Nc-1,j(i));                         % D_0_j
                A(i+2*m, i+cold_side_last_layer+2*m)=-1*gamma(Nc,j(i));                         % C_1_j
                A(i+2*m, i+cold_side_last_layer+3*m)=gamma(Nc,j(i))*exp(u(Nc,j(i))*d(Nc+1));    % D_1_j
            end
        
        end
        % A(2*m+1:2*m+m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Define Fourier Transformed Boundary Condition at Stationary-Oscillating Interface pt1 (z = z_N+1)
        for i = 1:m
            
            if j(i)==0              % From eq (34)
                b(i+3*m)=0;
                A(i+3*m, i+hot_side_first_layer-2*m)=k(N+Nc);                                               % C_N_0
                A(i+3*m, i+hot_side_first_layer)=-1*k(N+Nc+1);                                              % C_N+1_0
            elseif j(i)~=0          % From eq (36)
                b(i+3*m)=0;
                A(i+3*m, i+hot_side_first_layer-2*m)=gamma(N+Nc-1,j(i))*exp(u(N+Nc-1,j(i))*d(N+Nc));        % C_N_j
                A(i+3*m, i+hot_side_first_layer-m)=-1*gamma(N+Nc-1,j(i));                                   % D_N_j
                A(i+3*m, i+hot_side_first_layer)=-1*gamma(N+Nc,j(i));                                       % C_N+1_j
                A(i+3*m, i+hot_side_first_layer+m)=gamma(N+Nc,j(i))*exp(u(N+Nc,j(i))*d(N+Nc+1));            % D_N+1_j
            end
        
        end
        % A(3*m+1:3*m+m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Define Fourier Transformed Boundary Condition at Stationary-Oscillating Interface pt2 (z = z0 + d0)
        for i = 1:m
            
            if j(i)==0              % From eq (29)
                b(i+4*m)=0;
                A(i+4*m, i+cold_side_last_layer)=k(Nc);                                       % C_0_0
        
                for p = 1:m
        
                    if abs(-j_prime(p)) <= max(j)
    
                        if abs(-j_prime(p)) == 0
                        
                            A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     = A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     + h(1)*v_fun(j_prime(p))*d(Nc);                                 % C_0_0
                            A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   = A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   + h(1)*v_fun(j_prime(p));                                       % D_0_0
                            A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) + 0;                                                            % C_1_0
                            A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p));                                      % D_1_0
                        
                        elseif abs(-j_prime(p)) ~= 0
    
                            A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     = A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     + h(1)*v_fun(j_prime(p))*exp(u(Nc-1,-j_prime(p))*d(Nc));        % C_0_-j_prime
                            A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   = A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   + h(1)*v_fun(j_prime(p));                                       % D_0_-j_prime
                            A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p));                                      % C_1_-j_prime
                            A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p))*exp(u(Nc,-j_prime(p))*d(Nc+1));       % D_1_-j_prime
    
                        end
        
                    end
        
                end
        
            elseif j(i)~=0          % From eq (31)
                b(i+4*m)=0;
                A(i+4*m, i+cold_side_last_layer)=gamma(Nc-1,j(i))*exp(u(Nc-1,j(i))*d(Nc));                          % C_0_j
                A(i+4*m, i+cold_side_last_layer+m)=-1*gamma(Nc-1,j(i));                                             % D_0_j
        
                for p = 1:m
        
                    if abs(j(i)-j_prime(p)) <= max(j)
    
                        if abs(j(i)-j_prime(p)) == 0
                        
                            A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     = A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     + h(1)*v_fun(j_prime(p))*d(Nc);                                 % C_0_0
                            A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   = A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   + h(1)*v_fun(j_prime(p));                                       % D_0_0
                            A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) + 0;                                                            % C_1_0
                            A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p));                                      % D_1_0
                        
                        elseif abs(j(i)-j_prime(p)) ~= 0
    
                            A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     = A(i+4*m, i+cold_side_last_layer+(-j_prime(p)))     + h(1)*v_fun(j_prime(p))*exp(u(Nc-1,j(i)-j_prime(p))*d(Nc));        % C_0_j-j_prime
                            A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   = A(i+4*m, i+cold_side_last_layer+m+(-j_prime(p)))   + h(1)*v_fun(j_prime(p));                                           % D_0_j-j_prime
                            A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+2*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p));                                          % C_1_j-j_prime
                            A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) = A(i+4*m, i+cold_side_last_layer+3*m+(-j_prime(p))) + -h(1)*v_fun(j_prime(p))*exp(u(Nc,j(i)-j_prime(p))*d(Nc+1));       % D_1_j-j_prime
    
                        end
                                
        
                    end
        
                end
        
            end
        
        end
        % A(4*m+1:4*m+m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % Define Fourier Transformed Boundary Condition at Stationary-Oscillating Interface pt2 (z = z_N+1)
        for i = 1:m
        
            if j(i)==0              % From eq (33)
                b(i+5*m)=0;
                A(i+5*m, i+hot_side_first_layer)=k(N+Nc+1);                                       % C_N+1_0
        
                for p = 1:m
        
                    if abs(-j_prime(p)) <= max(j)
    
                        if abs(-j_prime(p)) == 0
                        
                            A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) = A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) + h(2)*w_fun(j_prime(p))*d(N+Nc);                                   % C_N_0
                            A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   + h(2)*w_fun(j_prime(p));                                           % D_N_0
                            A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     = A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     + 0;                                                                % C_N+1_0
                            A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   + -h(2)*w_fun(j_prime(p));                                          % D_N+1_0
                        
                        elseif abs(-j_prime(p)) ~= 0
    
                            A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) = A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) + h(2)*w_fun(j_prime(p))*exp(u(N+Nc-1,-j_prime(p))*d(N+Nc));        % C_N_-j_prime
                            A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   + h(2)*w_fun(j_prime(p));                                           % D_N_-j_prime
                            A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     = A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     + -h(2)*w_fun(j_prime(p));                                          % C_N+1_-j_prime
                            A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   + -h(2)*w_fun(j_prime(p))*exp(u(N+Nc,-j_prime(p))*d(N+Nc+1));       % D_N+1_-j_prime
    
                        end
                                
        
                    end
        
                end
        
            elseif j(i)~=0          % From eq (35)
                b(i+5*m)=0;
                A(i+5*m, i+hot_side_first_layer)=gamma(N+Nc,j(i));                                                                              % C_N+1_j
                A(i+5*m, i+hot_side_first_layer+m)=-1*gamma(N+Nc,j(i))*exp(u(N+Nc,j(i))*d(N+Nc+1));                                             % D_N+1_j
        
                for p = 1:m
        
                    if abs(j(i)-j_prime(p)) <= max(j)
    
                        if abs(j(i)-j_prime(p)) == 0
                        
                            A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) = A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) + h(2)*w_fun(j_prime(p))*d(N+Nc);                                           % C_N_0
                            A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   + h(2)*w_fun(j_prime(p));                                                   % D_N_0
                            A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     = A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     + 0;                                                                        % C_N+1_0
                            A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   + -h(2)*w_fun(j_prime(p));                                                  % D_N+1_0
                        
                        elseif abs(j(i)-j_prime(p)) ~= 0
    
                            A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) = A(i+5*m, i+hot_side_first_layer-2*m+(-j_prime(p))) + h(2)*w_fun(j_prime(p))*exp(u(N+Nc-1,j(i)-j_prime(p))*d(N+Nc));            % C_N_j-j_prime
                            A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer-m+(-j_prime(p)))   + h(2)*w_fun(j_prime(p));                                                   % D_N_j-j_prime
                            A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     = A(i+5*m, i+hot_side_first_layer+(-j_prime(p)))     + -h(2)*w_fun(j_prime(p));                                                  % C_N+1_j-j_prime
                            A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   = A(i+5*m, i+hot_side_first_layer+m+(-j_prime(p)))   + -h(2)*w_fun(j_prime(p))*exp(u(N+Nc,j(i)-j_prime(p))*d(N+Nc+1));           % D_N+1_j-j_prime
    
                        end
        
                    end
        
                end
        
            end
        
        end
        % A(5*m+1:5*m+m,1:(N+2)*2*m)
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    
        % Define Boundary Conditions at Surfaces Inside the Oscillating Layers
        if N > 1
            for g = Nc:N+Nc-2
                for i = 1:m
                    q=g-Nc+1;
                    if j(i)==0
                        % From eq (23)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=d(g+1);                                             % C_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1;                                             % D_n+1_0
        
                        % From eq (24)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=k(g+1);                                             % C_n_0
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*k(g+1+1);                                    % C_n+1_0
    
                    elseif j(i)~=0
                        % From eq (25)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=exp(u(g,j(i))*d(g+1));                              % C_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+2*m)=-1;                                             % C_n+1_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1*exp(u(g+1,j(i))*d(g+1+1));                   % D_n+1_j
    
                        % From eq (26)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=gamma(g,j(i))*exp(u(g,j(i))*d(g+1));                % C_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+m)=-1*gamma(g,j(i));                                 % D_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*gamma(g+1,j(i));                             % C_n+1_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+3*m)=gamma(g+1,j(i))*exp(u(g+1,j(i))*d(g+1+1));      % D_n+1_j
    
                    end
                
                end
    
            end
    
        end
        % A(6*m+1:6*m+2*m,1:(N+2)*2*m)
    
    
    
    
    
    
    
        % Define Boundary Conditions at Surfaces Inside the Cold-Side Layers
        if Nc > 1
            for g = 0:Nc-2
                for i = 1:m
                    q=g+1+N-1;
                    if j(i)==0
                        % From eq (23)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=d(g+1);                                             % C_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1;                                             % D_n+1_0
        
                        % From eq (24)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=k(g+1);                                             % C_n_0
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*k(g+1+1);                                    % C_n+1_0
    
                    elseif j(i)~=0
                        % From eq (25)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=exp(u(g,j(i))*d(g+1));                              % C_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+2*m)=-1;                                             % C_n+1_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1*exp(u(g+1,j(i))*d(g+1+1));                   % D_n+1_j
    
                        % From eq (26)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=gamma(g,j(i))*exp(u(g,j(i))*d(g+1));                % C_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+m)=-1*gamma(g,j(i));                                 % D_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*gamma(g+1,j(i));                             % C_n+1_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+3*m)=gamma(g+1,j(i))*exp(u(g+1,j(i))*d(g+1+1));      % D_n+1_j
    
                    end
                
                end
    
            end
    
        end
    
        % Define Boundary Conditions at Surfaces Inside the Hot-Side Layers
        if Nh > 1
            for g = Nc+N:Nc+N+Nh-2
                for i = 1:m
                    q=g-Nc-N+1+Nc-1+N-1;
                    if j(i)==0
                        % From eq (23)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=d(g+1);                                             % C_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_0
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1;                                             % D_n+1_0
        
                        % From eq (24)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=k(g+1);                                             % C_n_0
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*k(g+1+1);                                    % C_n+1_0
    
                    elseif j(i)~=0
                        % From eq (25)
                        b(i+(4+(2*q))*m)=0;
                        A(i+(4+(2*q))*m, i+(2*g)*m)=exp(u(g,j(i))*d(g+1));                              % C_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+m)=1;                                                % D_n_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+2*m)=-1;                                             % C_n+1_j
                        A(i+(4+(2*q))*m, i+(2*g)*m+3*m)=-1*exp(u(g+1,j(i))*d(g+1+1));                   % D_n+1_j
    
                        % From eq (26)
                        b(i+(5+(2*q))*m)=0;
                        A(i+(5+(2*q))*m, i+(2*g)*m)=gamma(g,j(i))*exp(u(g,j(i))*d(g+1));                % C_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+m)=-1*gamma(g,j(i));                                 % D_n_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+2*m)=-1*gamma(g+1,j(i));                             % C_n+1_j
                        A(i+(5+(2*q))*m, i+(2*g)*m+3*m)=gamma(g+1,j(i))*exp(u(g+1,j(i))*d(g+1+1));      % D_n+1_j
    
                    end
                
                end
    
            end
    
        end
        
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        
        % A
        % b
        
        % Calculate Constants
        C = A\b;
        
    
    end
    

    % Define Temperature Function
    function y = T(n, z, t)
        % n - layer number
        % z - position
        % t - time
        % m - number of elements in vector of j
        % C - constants of integration
        
        j = linspace(-(m-1)/2,(m-1)/2,m);
        
        y = 0;
        
        for i = 1:m
            y = y + Amp(n, j(i), z, m, C)*exp(1i*j(i)*w*t); % From eq (12)
        
        end

    end

    
    
    % Define Amplitude Function
    function y = Amp(n, j, z_pos, m, C)
        % n - layer number
        % j - index of summation
        % z - position
        % m - number of elements in vector of j
        % C - constants of integration
    
        if j==0
            % Indexing for the Vector of Constants is Weird (Order of Elements in the Vector C Defined Elsewhere)
            C_n_0 = C((n*2*m)+((m+1)/2));
            D_n_0 = C((n*2*m)+((m+1)/2)+m);
            y = C_n_0*(z_pos-z(n+1)) + D_n_0; % From eq (17)
        elseif j~=0
            C_n_j = C((n*2*m)+((m+1)/2)+j);
            D_n_j = C((n*2*m)+((m+1)/2)+m+j);
            y = C_n_j*exp(u(n,j)*(z_pos-z(n+1))) + D_n_j*exp(u(n,j)*(z(n+1)+d(n+1)-z_pos)); % From eq (18)
        end
        
    
    end
    
    
    
    % Define Thermal Penetration Depth Function
    function y = u(n, j)
        y = sqrt(1i*j*w/a(n+1));
    end
    
    % Define Gamma Function
    function y = gamma(n, j)
        y = k(n+1)*u(n, j);
    end
    
    % Define v (Rectangular Pulse Train Cold-Side) Function
    function y = v_fun(j)        
        y = (t(1)/t(4))*sinc(j*(t(1)/t(4)))*exp((1i*j*w*t(1))/(-2)); % From eq (15)
    end
    
    % Define w (Rectangular Pulse Train Hot-Side) Function
    function y = w_fun(j)
        y = ((t(3)-t(2))/t(4))*sinc(j*((t(3)-t(2))/t(4)))*exp((1i*j*w*(t(3)+t(2)))/(-2)); % From eq (16)
    end
    
    % Define Biot Number Function
    function y = biot(h, k, L)
        y=(h*L)/k;
    end


end









