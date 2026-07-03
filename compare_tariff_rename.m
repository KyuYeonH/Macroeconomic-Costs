% compare model
clc;
close all;
clear;

% 충격 리스트 및 제목 정의
shocks = {'etaus'};
shock_titles = {'US Tariff Shock on Chinese Imports'};

% 모델 실행 파일 정의
dynare_files = {'open_tariff_16.mod', 'open_tariff_25.mod'};
model_titles = {'Tariff=16%', 'Tariff=25%'};

% 변수 및 제목 정의
variables = {'y', 'ys', 'i', 'is', 'c', 'cs', 'rer', 'xds', 'xfs', 'xd', 'xf', 'infl', 'infls', 'R', 'Rs'};
titles = {'Output (China)', 'Output (US)', 'Capital inv (China)','Capital inv (US)', ...
          'Consumption (China)', 'Consumption (US)', 'Exchange Rate (China)','Export (China)','Export (US)','Wholesale goods (China)','Wholesale goods (US)' , ...
          'Inflation (China)', 'Inflation (US)', 'Interest rate (China)', 'Interest rate (US)'};

% 시간 설정
time = 1:25;

% 모델별 IRF 데이터 저장용 셀
model_irfs = cell(1, length(dynare_files));

% 각 모델에 대해 mod 파일을 단 한 번씩만 실행
for m = 1:length(dynare_files)
    eval(['dynare ', dynare_files{m}, ' noclearall;']);
    model_irfs{m} = oo_.irfs;  % 모든 충격에 대한 IRF 결과 저장
end

% 이제 IRF 결과를 활용하여 충격별로 비교용 구조체 생성
all_data = struct();
for s = 1:length(shocks)
    shock = shocks{s};
    shock_title = shock_titles{s};
    data = cell(1, length(dynare_files));

    for m = 1:length(dynare_files)
        for v = 1:length(variables)
            var_name = variables{v};
            data{m}.(var_name) = model_irfs{m}.([var_name, '_', shock]);
        end
    end

    all_data.(shock).models = data;
    all_data.(shock).shock_title = shock_title;
end

% 각 충격에 대해 그래프 비교 및 저장
for s = 1:length(shocks)
    shock = shocks{s};
    shock_title = all_data.(shock).shock_title;
    data = all_data.(shock).models;

    num_vars = length(variables);
    num_cols = 4;
    num_rows = ceil(num_vars / num_cols);

    f = figure('Position', [100, 100, 1200, 800]);
    
    for idx = 1:num_vars
        subplot(num_rows, num_cols, idx);
        plot(time, data{1}.(variables{idx}), '--b^', 'LineWidth', 1.5, 'MarkerSize', 6);
        hold on;
        plot(time, data{2}.(variables{idx}), '-rs', 'LineWidth', 1.5, 'MarkerSize', 6);
        hold off;

        xlabel(titles{idx});
        if idx == 1
            legend(model_titles, 'Location', 'best');
        end
        box on;
        grid on;
    end

    sgtitle(['Effect of ', shock_title], 'FontSize', 14, 'FontWeight', 'bold');

    filename = ['comparison_tariff', shock, '.png'];
    print(f, filename, '-dpng', '-r300');  % 300 dpi로 저장
end