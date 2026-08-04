import os
import numpy as np
import pandas as pd
from scipy.signal import butter, filtfilt
from scipy.stats import percentileofscore

# 设置工作目录
target_dir = r"Z:\\Lab stuff\\Helab protocols-v2\\kw's protocols\\20250923  SIM-synaptic Ca imaging\\raw data\\rat"
if os.path.exists(target_dir):
    os.chdir(target_dir)
    print(f"工作目录设置为: {os.getcwd()}")
else:
    print(f"错误：目录不存在 - {target_dir}")
    exit(1)

# 查找CSV文件
csv_files = [f for f in os.listdir() if f.endswith('.csv')]
n_files = len(csv_files)

# 初始化变量
Fave = []
F0ave = []
R_values = []  # 存储相关性R值
rmsCell = []
rmsCellLoc = []
sumCell = []
peakStats = {'count': [], 'times': [], 'amplitudes': [], 'areas': []}

def lowpass_filter(data, cutoff, fs, order=4):
    """低通滤波函数"""
    nyq = 0.5 * fs
    normal_cutoff = cutoff / nyq
    b, a = butter(order, normal_cutoff, btype='low', analog=False)
    y = filtfilt(b, a, data)
    return y

def calculate_rms(y_signal, window_size=50):
    """计算信号的最小RMS值"""
    n_points = len(y_signal)
    min_rms = float('inf')
    min_rms_loc = 0
    
    for i in range(n_points - window_size + 1):
        window_data = y_signal[i:i+window_size]
        rms_val = np.sqrt(np.mean(np.square(window_data)))
        if rms_val < min_rms:
            min_rms = rms_val
            min_rms_loc = i
    
    return min_rms, min_rms_loc

def detect_positive_peaks(y_signal, threshold, fs=6.25, min_peak_duration=5, min_peak_distance=10):
    """只检测正向峰值，忽略负向峰"""
    peak_start = []
    peak_end = []
    peak_max = []
    peak_area = []
    
    n_points = len(y_signal)
    
    # 只检测正向超过阈值的区域
    above_threshold = y_signal > threshold
    
    i = 0
    while i < n_points:
        # 寻找下一个正向超过阈值的区域
        while i < n_points and not above_threshold[i]:
            i += 1
        
        if i >= n_points:
            break
            
        # 找到峰值区域开始
        region_start = i
        region_max = y_signal[i]
        max_pos = i
        
        # 跟踪整个正向超过阈值的区域
        while i < n_points and above_threshold[i]:
            if y_signal[i] > region_max:
                region_max = y_signal[i]
                max_pos = i
            i += 1
        
        region_end = i
        region_duration = region_end - region_start
        
        # 确保峰值有最小持续时间
        if region_duration >= min_peak_duration:
            region_data = y_signal[region_start:region_end]
            
            # 额外验证：确保这是真正的正向峰
            peak_height = region_max - np.min(region_data)
            if peak_height > threshold * 0.5:  # 峰高至少为阈值的50%
                peak_start.append(region_start)
                peak_end.append(region_end)
                peak_max.append(region_max)
                peak_area.append(np.trapz(region_data))
        
        # 跳过最小峰间距
        i += min_peak_distance
    
    return peak_start, peak_end, peak_max, peak_area

def optimize_threshold_for_dFF(y_signal):
    """针对dF/F信号优化的阈值计算"""
    # 计算信号统计特征
    baseline = np.percentile(y_signal, 20)  # 使用20%分位数作为基线
    noise_data = y_signal[y_signal < np.percentile(y_signal, 75)]
    
    if len(noise_data) > 100:
        noise_level = np.std(noise_data)
    else:
        noise_level = np.std(y_signal)
    
    # 根据信号范围动态调整阈值
    signal_range = np.max(y_signal) - np.min(y_signal)
    
    # 针对您的信号范围(-0.05到0.25)优化阈值
    if signal_range < 0.05:  # 小幅度信号
        threshold_factor = 1
    else:  # 大幅度信号
        threshold_factor = 2
    
    optimized_threshold = baseline + threshold_factor * noise_level
    
    # 确保阈值在合理范围内(0.02-0.05)
    return max(min(optimized_threshold, 0.05), 0.02)

def refine_peaks(peak_start, peak_end, peak_max, peak_area, y_signal, min_valley_depth=0.005):
    """精炼峰值检测结果，确保峰谷分离明显"""
    refined_start = []
    refined_end = []
    refined_max = []
    refined_area = []
    
    for i in range(len(peak_start)):
        start = peak_start[i]
        end = peak_end[i]
        peak_data = y_signal[start:end]
        
        # 对于持续时间较长的峰，检查是否需要进一步分割
        if end - start > 40:            # 只有较长的峰才需要检查
            # 计算峰内的局部最小值
            valley_positions = []
            for j in range(1, len(peak_data) - 1):
                if peak_data[j] < peak_data[j-1] and peak_data[j] < peak_data[j+1]:
                    valley_positions.append(j)
            
            # 如果有明显的谷底且深度足够，进行分割
            if valley_positions:
                min_valley = min([peak_data[pos] for pos in valley_positions])
                max_peak = np.max(peak_data)
                
                if max_peak - min_valley > min_valley_depth:
                    # 按谷底位置分割
                    split_points = [0] + valley_positions + [len(peak_data)]
                    
                    for k in range(len(split_points) - 1):
                        sub_start = start + split_points[k]
                        sub_end = start + split_points[k + 1]
                        sub_data = y_signal[sub_start:sub_end]
                        
                        refined_start.append(sub_start)
                        refined_end.append(sub_end)
                        refined_max.append(np.max(sub_data))
                        refined_area.append(np.trapz(sub_data))
                    continue
        
        # 如果没有明显谷底或不需要分割，保留原峰值
        refined_start.append(start)
        refined_end.append(end)
        refined_max.append(peak_max[i])
        refined_area.append(peak_area[i])
    
    return refined_start, refined_end, refined_max, refined_area

def filter_negative_peaks(peak_start, peak_end, peak_max, y_signal, min_amplitude=0.02):
    """过滤掉负向峰和幅度太小的峰"""
    filtered_start = []
    filtered_end = []
    filtered_max = []
    filtered_area = []
    
    for i in range(len(peak_start)):
        start = peak_start[i]
        end = peak_end[i]
        peak_data = y_signal[start:end]
        
        # 计算峰值特征
        peak_min = np.min(peak_data)
        peak_height = peak_max[i] - peak_min
        peak_mean = np.mean(peak_data)
        
        # 过滤条件：
        # 1. 峰值幅度大于最小幅度
        # 2. 峰值平均值大于0（确保是正向）
        # 3. 峰值最大值大于基线（避免检测到负向波动）
        if (peak_height > min_amplitude and 
            peak_mean > 0 and 
            peak_max[i] > np.percentile(y_signal, 20)):
            
            filtered_start.append(start)
            filtered_end.append(end)
            filtered_max.append(peak_max[i])
            filtered_area.append(np.trapz(peak_data))
    
    return filtered_start, filtered_end, filtered_max, filtered_area

# 主处理循环
for a in range(n_files):
    filename = csv_files[a]
    print(f"\n处理文件: {filename}")
    
    try:
        data = pd.read_csv(filename)
        dataname = filename[:-4]
        
        # 提取数据（跳过第一行表头）
        raw_data = data.iloc[1:, 1:].values  # 跳过序号列
        
        # 确定ROI数量（每4列一个ROI）
        n_rois = raw_data.shape[1] // 4
        valid_length = raw_data.shape[0] - 8  # 排除前8个点
        
        # 初始化结果存储
        yy = np.zeros((n_rois, valid_length))
        rmsCell_a = []
        rmsCellLoc_a = []
        sumCell_a = []
        R_values_a = []  # 当前文件的R值
        peakStats_a = {'count': np.zeros(n_rois), 
                      'times': [[] for _ in range(n_rois)], 
                      'amplitudes': [[] for _ in range(n_rois)], 
                      'areas': [[] for _ in range(n_rois)]}
        
        for roi in range(n_rois):
            # 提取Mean列数据（每4列的第2列）
            col_start = roi * 4 + 1
            F = raw_data[:, col_start]  # 提取Mean数据
            
            # 低通滤波 (0.5Hz截止频率，采样率6.25Hz)
            F_LPF = lowpass_filter(F, 0.5, 6.25)
            
            # 排除前1.5秒的成像伪影(8个点)
            F = F[8:8+valid_length]
            F_LPF = F_LPF[8:8+valid_length]
            
            # 计算平均荧光
            Fave.append(np.mean(F_LPF))
            
            # dF/F计算 (分为2段)
            fragCount = 2
            y = []  # 存储dF/F结果
            sumF0 = 0
            frag_length = valid_length // fragCount
            
            for xx in range(fragCount):
                start = xx * frag_length
                end = (xx + 1) * frag_length if xx != fragCount - 1 else valid_length
                Frag = F_LPF[start:end]
                qtFrag = np.percentile(Frag, 20)  # 20%分位数作为F0
                sumF0 += qtFrag
                dFF_Frag = (Frag - qtFrag) / qtFrag
                y.extend(dFF_Frag)
            
            # 确保y长度与valid_length一致
            y = np.array(y[:valid_length])
            
            F0ave.append(sumF0 / fragCount)
            yy[roi, :] = y * 1   # 存储dF/F值
            
            # 计算原始信号与dF/F的相关性
            r = np.corrcoef(F_LPF, y)[0, 1]
            R_values_a.append(r)
            
            # RMS计算
            minRms, minRmsLoc = calculate_rms(y)
            rmsCell_a.append(minRms)
            rmsCellLoc_a.append(minRmsLoc)
            
            # 使用优化的阈值
            optimized_threshold = optimize_threshold_for_dFF(y)
            
            # 使用正向峰值检测
            peak_start, peak_end, peak_max, peak_area = detect_positive_peaks(
                y, optimized_threshold, fs=6.25,       #记得修改fs
                min_peak_duration=5,
                min_peak_distance=10
            )
            
            # 精炼峰值检测结果
            peak_start, peak_end, peak_max, peak_area = refine_peaks(
                peak_start, peak_end, peak_max, peak_area, y, min_valley_depth=0.005
            )
            
            # 过滤负向峰和幅度太小的峰
            peak_start, peak_end, peak_max, peak_area = filter_negative_peaks(
                peak_start, peak_end, peak_max, y, min_amplitude=0.02
            )
            
            # 存储峰值统计
            peakStats_a['count'][roi] = len(peak_start)
            peakStats_a['times'][roi] = peak_start
            peakStats_a['amplitudes'][roi] = peak_max
            peakStats_a['areas'][roi] = peak_area
            
            # 计算信号总和（大于阈值的部分）
            y_above_threshold = y.copy()
            y_above_threshold[y_above_threshold < optimized_threshold] = 0
            sumCell_a.append(np.sum(y_above_threshold))
            
            # 调试输出
            print(f"ROI {roi+1}: 检测到 {len(peak_start)} 个正向峰")
            print(f"  信号范围: {np.min(y):.3f} 到 {np.max(y):.3f}")
            print(f"  使用阈值: {optimized_threshold:.3f}")
            if len(peak_max) > 0:
                print(f"  峰值幅度: {[f'{amp:.3f}' for amp in peak_max]}")
        
        # 保存当前文件的R值
        R_values.extend(R_values_a)
        
        # 保存结果到Excel
        output_name = f'{dataname}_dFF.xlsx'
        with pd.ExcelWriter(output_name) as writer:
            # Sheet1: dF/F值
            pd.DataFrame(yy).to_excel(writer, sheet_name='dFF', index=False)
            
            # Sheet2: 统计信息（包含R值）
            stats_df = pd.DataFrame({
                'ROI': range(1, n_rois+1),
                'F_ave': Fave[-n_rois:],
                'F0_ave': F0ave[-n_rois:],
                'R_value': R_values_a,
                'RMS_Value': rmsCell_a,
                'Threshold': [optimized_threshold] * n_rois,
                'RMS_Location': rmsCellLoc_a,
                'Signal_Sum': sumCell_a,
                'Peak_Count': peakStats_a['count']
            })
            stats_df.to_excel(writer, sheet_name='Statistics', index=False)
            
            # Sheet3: 峰值统计
            peak_df = pd.DataFrame({
                'ROI': range(1, n_rois+1),
                'Peak_Count': peakStats_a['count'],
                'Peak_Times': [';'.join(map(str, t)) for t in peakStats_a['times']],
                'Peak_Amplitudes': [';'.join(map(str, a)) for a in peakStats_a['amplitudes']],
                'Peak_Areas': [';'.join(map(str, ar)) for ar in peakStats_a['areas']]
            })
            peak_df.to_excel(writer, sheet_name='PeakStats', index=False)
        
        print(f"完成处理: {filename} -> {output_name}")
        
    except Exception as e:
        print(f"处理文件{filename}时出错: {str(e)}")
        continue

print("\n所有文件处理完成！")