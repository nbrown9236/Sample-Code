# Sample code for manuscript: "Comparison of sample memory effects for vaporizers used in CFA analysis of water isotopes of ice-cores using cavity ring-down spectroscopy"

## Run Key Template:
### A Run Key is a CSV File that Describes which Segments of the Time Series Data to Analyze
 #### 4 Columns, with the Following Titles from Left to Right:
 #### run_ID,timestart,timestop,Description
 #### timestart and timestop coorespond to the start and end time of a segment that will be analyzed. The entry format is yyyymmddhhmmss
 #### There can be multiple columns, which each column cooresponding to a segment of that will be analyzed. This allows the user to analyze a dataset of nonconsecutive data

# Allan Deviation Analysis
```python
import numpy as np
import h5py
import matplotlib.pyplot as plt
import pandas as pd
from datetime import datetime


def allandeviation(filename,column,timelength=10**10,timelag=0, run_key = 0):
    """ Returns (integration time, allan deviation, valco position)
    filename is the name of the desired hdf5 file of continuous data in single quotes
    column is the listed name of the desired isotope data in single quotes (example: 'Delta_18_16')
    timelength (optional) allows you to specify the subset the data to a specified amount of time starting from the first data point"""
    pathstr = str(r'/users/noahbrown/COLDEX/HDF5/'+filename)
    HDF5_File = h5py.File(pathstr)
    headers = list(HDF5_File.keys())
    time = np.array(HDF5_File['time'])

    if column == str('17_excess'):
        O_17 = np.array(HDF5_File['Delta_17_16'])
        O_18 = np.array(HDF5_File['Delta_18_16']
        
        data = np.log(O_17/1000+1) - 0.528*np.log(O_18/1000+1)
    if column == str('D_excess'):
        D = np.array(HDF5_File['Delta_D_H'])
        O_18 = np.array(HDF5_File['Delta_18_16'])
        data = D - 8*(O_18)
    else:
        data = np.array(HDF5_File[column])
    if str('valco_pos') in headers: 
        valco_pos = HDF5_File['valco_pos']
    else:
        valco_pos = np.zeros(len(data))
    
    if run_key !=0:
        if column == str('17_excess'):
            O_17 = trim(pathstr,'Delta_17_16',run_key
            O_18 = trim(pathstr,'Delta_18_16',run_key)
            data = np.log(O_17/1000+1) - 0.528*np.log(O_18/1000+1)
        if column == str('D_excess'):
            D = trim(pathstr,'Delta_D_H',run_key)
            O_18 = trim(pathstr,'Delta_18_16',run_key)
            data = D - 8*(O_18)
        else:
            time = trim(pathstr,'time',run_key)
            data = trim(pathstr,column,run_key)
    i = 0
    while time[i] < time[0] + timelag and i<len(time)-1:
        i = i+1
    time = time[i:len(time)]
    data = data[i:len(data)]
    valco_pos = valco_pos[i:len(valco_pos)]
    if np.max(time) - np.min(time) > timelength:
        i = 0
        while time[i] < time[0] + timelength:
            i = i+1
        time = time[0:i+1]
        data = data[0:i+1]
        valco_pos = valco_pos[0:i+1]
    else:
        time = time
    data = data[0:len(time)]
    valco_pos = valco_pos[0:len(time)]
    dif_list = []                
    for i in range(len(time)-1):
        dif_list.append((time[i]-time[i+1]))
    t = np.mean(dif_list)*-1
    N = len(data)
    m = 2
    integ = []
    allanvar = []
    Int = np.floor(N/m)
    Int = int(Int)
    while m<N:
        if np.floor(N/m)<Int:
            Int = np.floor(N/m)
            Int = int(Int)
            integ = np.append(integ,Int*t)
            means = np.array([])
            for j in range(0,m):
                means = np.append(means, np.mean(data[(j)*Int:(j+1)*Int]))

                meandiffsq = np.array([])
            for j in range(1,len(means)):
                meandiffsq = np.append(meandiffsq, (means[j]-means[j-1])**2)
            allanvar = np.append(allanvar,1/(2*m)*np.sum(meandiffsq))
            m=m+1
        else:
            m=m+1
    

    allandev = np.sqrt(allanvar)
    return(integ,allandev)
    
    
    
    
    
    
    
def trim(filename,data,run_key,time_overwrite=np.array([0]),data_overwrite=np.array([0])):
    if time_overwrite[0] == 0 and data_overwrite[0] == 0:
        with h5py.File(filename) as file:
            time = np.array(file['time'])
            data = np.array(file[data])
        file.close()
    else:
        time = time_overwrite
        data = data_overwrite
    if run_key == 0:
        return(data)
    df = pd.read_csv(str('/Users/noahbrown/COLDEX/Run Keys/'+run_key))
    timestart_list = df.loc[:,'timestart']
    timestop_list = df.loc[:,'timestop']
    timestart = np.array([])
    timestop = np.array([])
    for i in range(len(timestart_list)):
        timestart_datetime = datetime.strptime(str(timestart_list[i]), "%Y%m%d%H%M%S")
        timestart_timestamp = datetime.timestamp(timestart_datetime)
        timestart = np.append(timestart,timestart_timestamp) 
        
    for i in range(len(timestop_list)):
        timestop_datetime = datetime.strptime(str(timestop_list[i]), "%Y%m%d%H%M%S")
        timestop_timestamp = datetime.timestamp(timestop_datetime)
        timestop = np.append(timestop,timestop_timestamp)
        
    time_arr = np.array([])
    data_arr = np.array([])
    
    for i in range(len(timestart)):
        for j in range(len(time)):
            if time[j] >= timestart[i]:
                break
        start = j
        for j in range(len(time)):
            if time[j] >= timestop[i]:
                break
        stop = j
        time_arr = np.append(time_arr,time[start:stop])
        data_arr = np.append(data_arr,data[start:stop])
    time = time_arr
    data = data_arr
    
    
    return(data)
```

# Calibration Script
```python
import numpy as np
import h5py
import matplotlib.pyplot as plt
import pandas as pd
from datetime import datetime
import plotly.express as px






#paths
path = '/users/noahbrown/COLDEX/HDF5/'
outputpath = '/users/noahbrown/COLDEX/HDF5/'
run_key_path = '/Users/noahbrown/COLDEX/Run Keys/'




def calibration(filename,dataname,dictionary,values,standards,trap_list,timelag = 0,run_key = 0,start_index=0,stop_index=0,time_overwrite = np.array([0]),data_overwrite = np.array([0]),valco_pos_overwrite = np.array([0]),mod_start = np.array([]),mod_stop = np.array([]),mod_value = np.array([]),timelength=10800,valco_pos_exists = True):

    pathstr = str(path+filename)
    labeldictionary = {'Delta_18_16':'Delta 18 O','Delta_17_16':'Delta 17 O','Delta_D_H':'Delta Deuterium'}
    if time_overwrite[0] == 0 and data_overwrite[0] == 0 and valco_pos_overwrite[0] == 0:
        with h5py.File(pathstr) as file:
            time = np.array(file['time'])
            data = np.array(file[dataname])
            if valco_pos_exists == True:
                valco_pos = np.array(file['valco_pos'])
        file.close()
    else:
        time = time_overwrite
        data = data_overwrite
        valco_pos = valco_pos_overwrite
    
    
    for i in range(len(time)):
        if time[i] >= time[0]+timelag:
            break
    timeind = i
    
    for i in range(len(time)):
        if time[i] >= time[0] + (10800-timelag):
            break
    timelengthind = i
    
    if run_key !=0:
        time = trim(pathstr,'time',run_key)
        data = trim(pathstr,dataname,run_key)
        if valco_pos_exists == True:
            valco_pos = trim(pathstr,'valco_pos',run_key)
    if start_index !=0 or stop_index !=0:
        time = time[start_index:stop_index]
        data = data[start_index:stop_index]
        if valco_pos_exists == True:
            valco_pos = valco_pos[start_index:stop_index]    
    if len(mod_start) != 0 and len(mod_stop) != 0 and len(mod_value) != 0:
        for i in range(len(mod_start)):
            valco_pos[mod_start[i]:mod_stop[i]] = mod_value[i]
    
        
    
    data_dictionary = {'Sample':[],'SW2':[],'CW':[],'SPS2':[],'BW':[],'KD':[],'SPG':[],'WGW':[],'18MegaOhm':[]}
    time_dictionary = {'Sample':[],'SW2':[],'CW':[],'SPS2':[],'BW':[],'KD':[],'SPG':[],'WGW':[],'18MegaOhm':[]}
        
    data_1 = np.array([])
    time_1 = np.array([])
    data_2 = np.array([])
    time_2 = np.array([])
    data_3 = np.array([])
    time_3 = np.array([])
    data_4 = np.array([])
    time_4 = np.array([])
    data_5 = np.array([])
    time_5 = np.array([])
    data_6 = np.array([])
    time_6 = np.array([])
    
    start = 0
    if valco_pos_exists == True:
        for i in range(timeind,len(valco_pos)-timelengthind):
            if valco_pos[i] == 1 and valco_pos[i-timeind] == 1 and (valco_pos[i-timeind-1] !=1 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 1
                start = i
            if valco_pos[i] == 1 and i == start+timelengthind:
                stop = i
                data_1 = np.append(data_1,data[start:stop])
                time_1 = np.append(time_1,time[start:stop])
            if valco_pos[i] == 2 and valco_pos[i-timeind] == 2 and (valco_pos[i-timeind-1] !=2 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 2
                start = i
            if valco_pos[i] == 2 and i == start+timelengthind:
                stop = i
                data_2 = np.append(data_2,data[start:stop])
                time_2 = np.append(time_2,time[start:stop])
            if valco_pos[i] == 3 and valco_pos[i-timeind] == 3 and (valco_pos[i-timeind-1] !=3 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 3
                start = i
            if valco_pos[i] == 3 and i == start+timelengthind:
                stop = i
                data_3 = np.append(data_3,data[start:stop])
                time_3 = np.append(time_3,time[start:stop])
            if valco_pos[i] == 4 and valco_pos[i-timeind] == 4 and (valco_pos[i-timeind-1] !=4 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 4
                start = i
            if valco_pos[i] == 4 and i == start+timelengthind:
                stop = i
                data_4 = np.append(data_4,data[start:stop])
                time_4 = np.append(time_4,time[start:stop])
            if valco_pos[i] == 5 and valco_pos[i-timeind] == 5 and (valco_pos[i-timeind-1] !=5 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 5
                start = i
            if valco_pos[i] == 5 and i == start+timelengthind:
                stop = i
                data_5 = np.append(data_5,data[start:stop])
                time_5 = np.append(time_5,time[start:stop])
            if valco_pos[i] == 6 and valco_pos[i-timeind] == 6 and (valco_pos[i-timeind-1] !=6 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 6
                start = i
            if valco_pos[i] == 6 and i == start+timelengthind:
                stop = i
                data_6 = np.append(data_6,data[start:stop])
                time_6 = np.append(time_6,time[start:stop])

        
        data_dictionary[dictionary[1]] = data_1
        time_dictionary[dictionary[1]] = time_1
        data_dictionary[dictionary[2]] = data_2
        time_dictionary[dictionary[2]] = time_2
        data_dictionary[dictionary[3]] = data_3
        time_dictionary[dictionary[3]] = time_3
        data_dictionary[dictionary[4]] = data_4
        time_dictionary[dictionary[4]] = time_4
        data_dictionary[dictionary[5]] = data_5
        time_dictionary[dictionary[5]] = time_5
        data_dictionary[dictionary[6]] = data_6
        time_dictionary[dictionary[6]] = time_6
    
    if valco_pos_exists == False:
        Description = description(filename,run_key)
        for i in range(1,len(Description)-1):
            if (Description[i] in standards or Description[i] in trap_list) and ((Description[i] != Description[i-1]) or i-1 == 0):
                start = i
            if (Description[i] in standards or Description[i] in trap_list) and ((Description[i] != Description[i+1]) or i == len(Description)-1): 
                stop = i
                time_dictionary[Description[i]].extend(time[start+int(timelength):stop])
                data_dictionary[Description[i]].extend(data[start+int(timelength):stop])
    
    
    plt.figure()
    plt.plot(time,data,label ='Raw Data')
    for i in standards:
        plt.plot(time_dictionary[i],data_dictionary[i],'.',label = i)
    for i in trap_list:
        plt.plot(time_dictionary[i],data_dictionary[i],'.',label = i)
    plt.title(labeldictionary[dataname]+' calibration segments')
    plt.xlabel('Unix Timestamp')
    plt.ylabel(labeldictionary[dataname]+'(per mil)')
    plt.legend()
    plt.show()
    
    
    

    
        
                   
   
    
            
    
    
        
    

    
    
    

    
    

    calibrate_means = np.array([])
    calibrate_values = np.array([])
    for i in range(len(standards)):
        calibrate_means = np.append(calibrate_means,np.mean(data_dictionary[standards[i]]))
        calibrate_values = np.append(calibrate_values,values[standards[i]][dataname])
    trap_means = np.array([])
    trap_values = np.array([])
    for i in range(len(trap_list)):
        trap_means = np.append(trap_means,np.mean(data_dictionary[trap_list[i]]))
        trap_values = np.append(trap_values,values[trap_list[i]][dataname])
    
    

    linreg = np.polyfit(calibrate_means,calibrate_values,1, full = True)
    coefficients = linreg[0]
    m = coefficients[0]
    b = coefficients[1]
    residuals = linreg[1]
    singularvalues = linreg[3]
    rcond = linreg[4]
    x = np.arange(np.min(calibrate_means),np.max(calibrate_means)+1,1)
    y = x*m + b
    trap_errors = np.zeros(len(trap_list))
    for i in range(len(trap_list)):
        trap_errors[i] = trap_values[i] - (m*trap_means[i] + b)
    
    
    return(m,b,trap_errors)
    
    
def calibration_display(path,run_key_path,filename,dataname,dictionary,values,standards,trap_list,timelag = 0,run_key = 0,time_overwrite = np.array([0]),data_overwrite = np.array([0]),valco_pos_overwrite = np.array([0]),mod_start = np.array([]),mod_stop = np.array([]),mod_value = np.array([]),timelength = 10800,valco_pos_exists = True):
    

    
    pathstr = str(path+filename)
    labeldictionary = {'Delta_18_16':'Delta 18 O','Delta_17_16':'Delta 17 O','Delta_D_H':'Delta Deuterium'}
    if time_overwrite[0] == 0 and data_overwrite[0] == 0 and valco_pos_overwrite[0] == 0:
        with h5py.File(pathstr) as file:
            time = np.array(file['time'])
            data = np.array(file[dataname])
            if valco_pos_exists == True:
                valco_pos = np.array(file['valco_pos'])
        file.close()
    else:
        time = time_overwrite
        data = data_overwrite
        valco_pos = valco_pos_overwrite
    
    
    for i in range(len(time)):
        if time[i] >= time[0]+timelag:
            break
    timeind = i
    
    for i in range(len(time)):
        if time[i] >= time[0] + (10800-timelag):
            break
    timelengthind = i
    
    if run_key !=0:
        time = trim(path,filename,'time',run_key_path,run_key)
        data = trim(path,filename,dataname,run_key_path,run_key)
        if valco_pos_exists == True:
            valco_pos = trim(path,filename,'valco_pos',run_key_path,run_key)   
    if len(mod_start) != 0 and len(mod_stop) != 0 and len(mod_value) != 0:
        for i in range(len(mod_start)):
            valco_pos[mod_start[i]:mod_stop[i]] = mod_value[i]
    

    
    data_dictionary = {'Sample':[],'SW2':[],'CW':[],'SPS2':[],'BW':[],'KD':[],'SPG':[],'WGW':[],'18MegaOhm':[]}
    time_dictionary = {'Sample':[],'SW2':[],'CW':[],'SPS2':[],'BW':[],'KD':[],'SPG':[],'WGW':[],'18MegaOhm':[]}
        
    data_1 = np.array([])
    time_1 = np.array([])
    data_2 = np.array([])
    time_2 = np.array([])
    data_3 = np.array([])
    time_3 = np.array([])
    data_4 = np.array([])
    time_4 = np.array([])
    data_5 = np.array([])
    time_5 = np.array([])
    data_6 = np.array([])
    time_6 = np.array([])
    
    start = 0
    if valco_pos_exists == True:
        for i in range(timeind,len(valco_pos)-timelengthind):
            if valco_pos[i] == 1 and valco_pos[i-timeind] == 1 and (valco_pos[i-timeind-1] !=1 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 1
                start = i
            if valco_pos[i] == 1 and i == start+timelengthind:
                stop = i
                data_1 = np.append(data_1,data[start:stop])
                time_1 = np.append(time_1,time[start:stop])
            if valco_pos[i] == 2 and valco_pos[i-timeind] == 2 and (valco_pos[i-timeind-1] !=2 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 2
                start = i
            if valco_pos[i] == 2 and i == start+timelengthind:
                stop = i
                data_2 = np.append(data_2,data[start:stop])
                time_2 = np.append(time_2,time[start:stop])
            if valco_pos[i] == 3 and valco_pos[i-timeind] == 3 and (valco_pos[i-timeind-1] !=3 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 3
                start = i
            if valco_pos[i] == 3 and i == start+timelengthind:
                stop = i
                data_3 = np.append(data_3,data[start:stop])
                time_3 = np.append(time_3,time[start:stop])
            if valco_pos[i] == 4 and valco_pos[i-timeind] == 4 and (valco_pos[i-timeind-1] !=4 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 4
                start = i
            if valco_pos[i] == 4 and i == start+timelengthind:
                stop = i
                data_4 = np.append(data_4,data[start:stop])
                time_4 = np.append(time_4,time[start:stop])
            if valco_pos[i] == 5 and valco_pos[i-timeind] == 5 and (valco_pos[i-timeind-1] !=5 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 5
                start = i
            if valco_pos[i] == 5 and i == start+timelengthind:
                stop = i
                data_5 = np.append(data_5,data[start:stop])
                time_5 = np.append(time_5,time[start:stop])
            if valco_pos[i] == 6 and valco_pos[i-timeind] == 6 and (valco_pos[i-timeind-1] !=6 or i-timeind-1 == 0) and valco_pos[i+timelengthind] == 
                start = i
            if valco_pos[i] == 6 and i == start+timelengthind:
                stop = i
                data_6 = np.append(data_6,data[start:stop])
                time_6 = np.append(time_6,time[start:stop])

        
        data_dictionary[dictionary[1]] = data_1
        time_dictionary[dictionary[1]] = time_1
        data_dictionary[dictionary[2]] = data_2
        time_dictionary[dictionary[2]] = time_2
        data_dictionary[dictionary[3]] = data_3
        time_dictionary[dictionary[3]] = time_3
        data_dictionary[dictionary[4]] = data_4
        time_dictionary[dictionary[4]] = time_4
        data_dictionary[dictionary[5]] = data_5
        time_dictionary[dictionary[5]] = time_5
        data_dictionary[dictionary[6]] = data_6
        time_dictionary[dictionary[6]] = time_6
    
    if valco_pos_exists == False:
        Description = description(path,run_key_path,filename,run_key)
        for i in range(1,len(Description)-1):
            if (Description[i] in standards or Description[i] in trap_list) and ((Description[i] != Description[i-1]) or i-1 == 0):
                start = i
            if (Description[i] in standards or Description[i] in trap_list) and ((Description[i] != Description[i+1]) or i == len(Description)-1): 
                stop = i
                time_dictionary[Description[i]].extend(time[start+int(timelength):stop])
                data_dictionary[Description[i]].extend(data[start+int(timelength):stop])
    
    
    plt.figure()
    plt.plot(time,data,label ='Raw Data')
    for i in standards:
        plt.plot(time_dictionary[i],data_dictionary[i],'.',label = i)
    for i in trap_list:
        plt.plot(time_dictionary[i],data_dictionary[i],'.',label = i)
    plt.title(labeldictionary[dataname]+' calibration segments')
    plt.xlabel('Unix Timestamp')
    plt.ylabel(labeldictionary[dataname]+'(per mil)')
    plt.legend()
    plt.show()
    
    
    

    
        
                   
   
    
            
    

    
    values_SW2 = {'Delta_18_16':-10.50,'Delta_D_H':-76.13,'Delta_17_16':-5.7107,'Excess_17':33}
    values_CW = {'Delta_18_16':-32.88,'Delta_D_H':-262.24,'Delta_17_16':-17.8807,'Excess_17':25}
    values_SPS2 = {'Delta_18_16':-46.23,'Delta_D_H':-361.51,'Delta_17_16':-25.1210,'Excess_17':15}

    
    

    calibrate_means = np.array([])
    calibrate_values = np.array([])
    for i in range(len(standards)):
        calibrate_means = np.append(calibrate_means,np.mean(data_dictionary[standards[i]]))
        calibrate_values = np.append(calibrate_values,values[standards[i]][dataname])
    trap_means = np.array([])
    trap_values = np.array([])
    for i in range(len(trap_list)):
        trap_means = np.append(trap_means,np.mean(data_dictionary[trap_list[i]]))
        trap_values = np.append(trap_values,values[trap_list[i]][dataname])
    
    

    linreg = np.polyfit(calibrate_means,calibrate_values,1, full = True)
    coefficients = linreg[0]
    m = coefficients[0]
    b = coefficients[1]
    residuals = linreg[1]
    singularvalues = linreg[3]
    rcond = linreg[4]
    x = np.arange(np.min(calibrate_means),np.max(calibrate_means)+1,1)
    y = x*m + b
    trap_errors = np.zeros(len(trap_list))
    for i in range(len(trap_list)):
        trap_errors[i] = trap_values[i] - (m*trap_means[i] + b)
    x = np.arange(np.min(calibrate_means),np.max(calibrate_means)+1,1)
    print(labeldictionary[dataname]+' calibration:')
    plt.figure()
    plt.plot(calibrate_means,calibrate_values,'o')
    plt.plot(trap_means,trap_values,'o')
    plt.plot(x,y,'--')
    for i in range(len(trap_errors)):
        plt.text(trap_means[i],trap_values[i],str('Trap Error ' + trap_list[i] + ': '+ str(trap_errors[i])))
    plt.xlabel("Observed Values (per mil)")
    plt.ylabel("Expected Values (per mil)")
    #print("Trap Error =",trap_errors)
    print("m = ",m)
    print("b = ",b)
    print("residuals = ", residuals)
    print("singular values = ", singularvalues)
    print("r condition = ", rcond)
    plt.show()
    
    return(m,b,trap_errors)

def trim(path,filename,data,run_key_path,run_key,time_overwrite=np.array([0]),data_overwrite=np.array([0])):
    if time_overwrite[0] == 0 and data_overwrite[0] == 0:
        with h5py.File(path+filename) as file:
            time = np.array(file['time'])
            data = np.array(file[data])
        file.close()
    else:
        time = time_overwrite
        data = data_overwrite
    if run_key == 0:
        return(data)
    df = pd.read_csv(run_key_path+run_key)
    timestart_list = df.loc[:,'timestart']
    timestop_list = df.loc[:,'timestop']
    timestart = np.array([])
    timestop = np.array([])
    for i in range(len(timestart_list)):
        timestart_datetime = datetime.strptime(str(timestart_list[i]), "%Y%m%d%H%M%S")
        timestart_timestamp = datetime.timestamp(timestart_datetime)
        timestart = np.append(timestart,timestart_timestamp) 
        
    for i in range(len(timestop_list)):
        timestop_datetime = datetime.strptime(str(timestop_list[i]), "%Y%m%d%H%M%S")
        timestop_timestamp = datetime.timestamp(timestop_datetime)
        timestop = np.append(timestop,timestop_timestamp)
        
    time_arr = np.array([])
    data_arr = np.array([])
    
    for i in range(len(timestart)):
        for j in range(len(time)):
            if time[j] >= timestart[i]:
                break
        start = j
        for j in range(len(time)):
            if time[j] >= timestop[i]:
                break
        stop = j
        time_arr = np.append(time_arr,time[start:stop])
        data_arr = np.append(data_arr,data[start:stop])
    time = time_arr
    data = data_arr
    
    
    return(data)




def calibrate(path,run_key_path,filename,dataname,dictionary,values,standards_list,trap_list,timelag = 0,run_key = 0,mod_start = np.array([0]),mod_stop = np.array([0]),mod_value = np.array([0]),time_overwrite = np.array([0]),data_overwrite = np.array([0]),valco_pos_overwrite = np.array([0]),valco_pos_exists = True):
    
    dict_1 = {0:'None',1:'Sample',2:'SW2',3:'SPS2',4:'CW',5:'18MegaOhm',6:'None'}
    dict_2 = {0:'None',1:'Sample',2:'SW2',3:'CW',4:'SPS2',5:'18MegaOhm',6:'None'}
    
    pathstr = str(path+filename)
    
    if run_key !=0:
        time = trim(path,filename,'time',run_key_path,run_key)
        data = trim(path,filename,dataname,run_key_path,run_key)
        if valco_pos_exists == True:
            valco_pos = trim(path,filename,'valco_pos',run_key_path,run_key)
    else:
        if time_overwrite[0] == 0 and data_overwrite[0] == 0 and valco_pos_overwrite[0] == 0:
            with h5py.File(pathstr) as file:
                time = np.array(file['time'])
                data = np.array(file[dataname])
                if valco_pos_exists == True:
                    valco_pos = np.array(file['valco_pos'])
            file.close()
        else:
            time = time_overwrite
            data = data_overwrite
            if valco_pos_exists == True:
                valco_pos = valco_pos_overwrite

    
    for i in range(len(time)):
        if time[i] >= time[0]+timelag:
            break
    timeind = i
    
    
    if len(mod_start) != 0 and len(mod_stop) != 0 and len(mod_value) != 0:
        for i in range(len(mod_start)):
            valco_pos[mod_start[i]:mod_stop[i]] = mod_value[i]
    data_calibrated = np.array([])
    time_new = np.array([])
    valco_pos_new = np.array([])
    sample_start_ind = 0
    sample_stop_ind = 0
    calib_start_ind = timeind
    calib_start_ind = 0
    
    if valco_pos_exists == True:

        m,b,trap_error = calibration_display(path,run_key_path,filename,dataname,dictionary,values,standards_list,trap_list,timelag,run_key,time_overwrite,data_overwrite,valco_pos_overwrite,mod_start,mod_stop,mod_value,timelag,valco_pos_exists)
        data_calibrated_tmp = data*m+b
        data_calibrated = np.append(data_calibrated,data_calibrated_tmp)
        time_new = np.append(time_new,time)
        valco_pos_new = np.append(valco_pos_new,valco_pos[calib_start_ind:i])
    else:
        Description = description(path,run_key_path,filename,run_key)
        m,b,trap_error = calibration_display(path,run_key_path,filename,dataname,dictionary,values,standards_list,trap_list,timelag,run_key,time_overwrite,data_overwrite,valco_pos_overwrite,mod_start,mod_stop,mod_value,timelag,valco_pos_exists)
        data_calibrated_tmp = data*m+b
        data_calibrated = np.append(data_calibrated,data_calibrated_tmp)
        time_new = np.append(time_new,time)
        calib_start_ind = i
        valco_pos_new = np.array([])
    return(data_calibrated,time_new,valco_pos_new)
    

def description(path,run_key_path,filename,run_key):
    pathstr = str(path+filename)
    time = trim(path,filename,'time',run_key_path,run_key)
    df = pd.read_csv(run_key_path+run_key)
    timestart_list = list(df.loc[:,'timestart'])
    timestop_list = list(df.loc[:,'timestop'])
    timestart_list.append(timestop_list[-1])
    timestring_list = timestart_list
    timestamps = np.array([])
    for i in range(len(timestring_list)):
        Datetime = datetime.strptime(str(timestring_list[i]), "%Y%m%d%H%M%S")
        timestamp = datetime.timestamp(Datetime)
        timestamps = np.append(timestamps,timestamp)
    description_list = list(df.loc[:,'Description'])
    indices = np.array([])
    for timestamp in timestamps:
        for i in range(len(time)):
            if time[i] >= timestamp:
                break
        indices = np.append(indices,i)
    description = list(range(len(time)))
    for i in range(len(indices)-1):
        for j in range(int(indices[i]),int(indices[i+1])):
            description[j] = description_list[i]

    return(description)
            
            


def report(path,outputpath,run_key_path,filename,standards_list,trap_list,timelag = 0,run_key = 0,start_index=0,stop_index=0,time_overwrite = np.array([0]),data_overwrite = np.array([0]),valco_pos_overwrite = np.array([0]),mod_start = np.array([]),mod_stop = np.array([]),mod_value = np.array([]),instrument = 'mildred',outputfilename = str(outputpath+'_report.csv'),valco_pos_exists = True):
    pathstr = str(path+filename)
    isotopelist = list(['Delta 18 O','Delta 17 O','Delta Deuterium'])
    columndictionary = {'Delta 18 O':'Delta_18_16','Delta 17 O':'Delta_17_16','Delta Deuterium':'Delta_D_H'}
    
    dict_1 = {0:'None',1:'Sample',2:'SW2',3:'SPS2',4:'CW',5:'18MegaOhm',6:'None'}
    dict_2 = {0:'None',1:'Sample',2:'SW2',3:'CW',4:'SPS2',5:'18MegaOhm',6:'None'}
    dict_3 = {0:'None',1:'Sample',2:'SW2',3:'BW',4:'CW',5:'SPS2',6:'Condition Water'}
    
    if instrument == 'mildred':
        values_SW2 = {'Delta_18_16':-9.75,'Delta_D_H':-73.34,'Delta_17_16':-5.1270,'Excess_17':33}
        values_CW = {'Delta_18_16':-32.64,'Delta_D_H':-262.71,'Delta_17_16':-17.3443,'Excess_17':25}
        values_SPS2 = {'Delta_18_16':-46.23,'Delta_D_H':-361.51,'Delta_17_16':-24.6673,'Excess_17':15}
        values_BW = {'Delta_18_16':-20.04,'Delta_D_H':-156.92,'Delta_17_16':-10.6188,'Excess_17':13}
        values_KD = {'Delta_18_16':0,'Delta_D_H':0.65,'Delta_17_16':-0.0030,'Excess_17':-3}
        values_SPG = {'Delta_18_16':-55.39,'Delta_D_H':-435.31,'Delta_17_16':-29.6400,'Excess_17':-11}
        values_WGW = {'Delta_18_16':-39.77,'Delta_D_H':-318.82,'Delta_17_16':-21.1859,'Excess_17':14}
        values = {'SW2':values_SW2,'CW':values_CW,'SPS2':values_SPS2,'BW':values_BW,'KD':values_KD,'SPG':values_SPG,'WGW':values_WGW}
    if instrument == 'OSU':
        values_SW2 = {'Delta_18_16':-10.52,'Delta_D_H':-76.15,'Delta_17_16':-5.5356,'Excess_17':33}
        values_CW = {'Delta_18_16':-32.93,'Delta_D_H':-262.71,'Delta_17_16':-17.4998,'Excess_17':25}
        values_SPS2 = {'Delta_18_16':-46.23,'Delta_D_H':-361.51,'Delta_17_16':-24.6673,'Excess_17':15}
        values_BW = {'Delta_18_16':-20.04,'Delta_D_H':-156.92,'Delta_17_16':-10.6188,'Excess_17':13}
        values_KD = {'Delta_18_16':0,'Delta_D_H':0.65,'Delta_17_16':-0.0030,'Excess_17':-3}
        values_SPG = {'Delta_18_16':-55.39,'Delta_D_H':-435.31,'Delta_17_16':-29.6400,'Excess_17':-11}
        values_WGW = {'Delta_18_16':-39.77,'Delta_D_H':-318.82,'Delta_17_16':-21.1859,'Excess_17':14}
        values = {'SW2':values_SW2,'CW':values_CW,'SPS2':values_SPS2,'BW':values_BW,'KD':values_KD,'SPG':values_SPG,'WGW':values_WGW}
    if instrument == 'Phoenix':
        values_SW2 = {'Delta_18_16':-10.93,'Delta_D_H':-78.23,'Delta_17_16':-5.7532,'Excess_17':33}
        values_CW = {'Delta_18_16':-33.64,'Delta_D_H':-265.95,'Delta_17_16':-17.8808,'Excess_17':25}
        values_SPS2 = {'Delta_18_16':-46.88,'Delta_D_H':-364.66,'Delta_17_16':-25.0184,'Excess_17':15}
        values_BW = {'Delta_18_16':-20.01,'Delta_D_H':-156.87,'Delta_17_16':-10.6028,'Excess_17':13}
        values_KD = {'Delta_18_16':0,'Delta_D_H':0.65,'Delta_17_16':-0.0030,'Excess_17':-3}
        values_SPG = {'Delta_18_16':-55.39,'Delta_D_H':-435.31,'Delta_17_16':-29.6400,'Excess_17':-11}
        values_WGW = {'Delta_18_16':-39.77,'Delta_D_H':-318.82,'Delta_17_16':-21.1859,'Excess_17':14}
        values = {'SW2':values_SW2,'CW':values_CW,'SPS2':values_SPS2,'BW':values_BW,'KD':values_KD,'SPG':values_SPG,'WGW':values_WGW}
    
    

    time = trim(path,filename,'time',run_key_path,run_key,time_overwrite,data_overwrite)
    
    if instrument == 'mildred' or instrument == 'Phoenix':
        
        if time[-1] < 1666767600:
            dictionary = dict_1
        if time[-1] > 1666767600:
            dictionary = dict_2
    if instrument == 'OSU':
        dictionary = dict_3
            
        
    
    

    pzt_1 = trim(path,filename,'pzt1_offset',run_key_path,run_key,time_overwrite,data_overwrite)
    pzt_2 = trim(path,filename,'pzt2_offset',run_key_path,run_key,time_overwrite,data_overwrite)
    pzt_3 = trim(path,filename,'pzt3_offset',run_key_path,run_key,time_overwrite,data_overwrite)
    pzt_4 = trim(path,filename,'pzt4_offset',run_key_path,run_key,time_overwrite,data_overwrite)
    pzt_5 = trim(path,filename,'pzt5_offset',run_key_path,run_key,time_overwrite,data_overwrite)

    
    plt.figure()
    plt.plot(time,pzt_1,label = 'pzt1')
    plt.plot(time,pzt_2,label = 'pzt2')
    plt.plot(time,pzt_3,label = 'pzt3')
    plt.plot(time,pzt_4,label = 'pzt4')
    plt.plot(time,pzt_5,label = 'pzt5')
    plt.xlabel('Unix Timestamp')
    plt.ylabel('Pzt Offset')
    plt.title('Pzt Offset')
    plt.legend()
    plt.show()
    
    df_raw_data = pd.DataFrame(columns = ['Datetime','Delta 18 O','Delta 17 O','Delta Deuterium'])
        
    for i in isotopelist:
        time = trim(path,filename,'time',run_key_path,run_key,time_overwrite,data_overwrite)
        data = trim(path,filename,columndictionary[i],run_key_path,run_key,data_overwrite,data_overwrite)
        datetime_plot = np.array([])
        
        plt.figure()
        plt.plot(time,data)
        plt.xlabel('Unix Timestamp')
        plt.ylabel(str(i + '(per mil)'))
        plt.title(str(i + ' Raw Data'))
        plt.show()
        
        
    df = pd.DataFrame(columns = ['Unix Timestamp','Description',isotopelist[0],isotopelist[1],isotopelist[2],'O 17 Excess','D_excess'])    

    for i in isotopelist:
        data_calibrated,time_new,valco_pos_new = calibrate(path,run_key_path,filename,columndictionary[i],dictionary,values,standards_list,trap_list,timelag,run_key,mod_start=mod_start,mod_stop=mod_stop,mod_value=mod_value,time_overwrite=time_overwrite,data_overwrite=time_overwrite,valco_pos_overwrite=valco_pos_overwrite,valco_pos_exists=valco_pos_exists)
        df[i] = data_calibrated
    
   
    df['Unix Timestamp'] = time_new
    if valco_pos_exists == True:
        valco_pos = trim(path,filename,'valco_pos',run_key_path,run_key)
        Description = list(range(len(valco_pos)))
        for i in range(len(valco_pos)):
            Description[i] = dictionary[int(valco_pos[i])]
    else:
        Description = description(path,run_key_path,filename,run_key)
                
    df['Description'] = Description
    O_18 = np.array(df['Delta 18 O'])
    O_17 = np.array(df['Delta 17 O'])
    D = np.array(df['Delta Deuterium'])
    O_17_excess = (np.log(O_17/1000 + 1.0) - 0.528*np.log(O_18/1000 + 1.0))*10**6
    D_excess = D - 8*(O_18)
    df['O 17 Excess'] = O_17_excess
    df['D Excess'] = D_excess
    df.to_csv(outputfilename)
    return(df)
```

# Transition Analysis Script
## Input file must be a CSV containing calibrated data with columns titled as: Unix Timestamp, Description, Delta 18 O, Delta 17 O, Delta Deuterium, O 17 Excess, and D Excess. Output files from the calibration script will be in this format.
```python
import pandas as pd
import matplotlib.pyplot as plt


def smoothing_factor(filename,isotope):

"Input file must be a CSV containing calibrated data with columns titled as: Unix Timestamp, Description, Delta 18 O, Delta 17 O, Delta Deuterium, O 17 Excess, and D Excess. Output files from the calibration script will be in this format."
    if isotope == str('Delta 18 O'):
        time = filename['Unix Timestamp']
        data = filename['Delta 18 O']
        values = {'SW2':-10.50,'SPS2':-46.23,'CW':-32.88}
    if isotope == str('Delta Deuterium'):
        time = filename['Unix Timestamp']
        data = filename['Delta Deuterium']
        values = {'SW2':-76.13,'SPS2':-361.51,'CW':-262.24}
    if isotope == str('Delta 17 O'):
        time = filename['Unix Timestamp']
        data = filename['Delta 17 O']
        values = {'SW2':-5.7107,'SPS2':-25.1210,'CW':-17.8807}
    if isotope == str('O 17 Excess'):
        time = filename['Unix Timestamp']
        data = filename['O 17 Excess']
        values = {'SW2':33,'SPS2':15,'CW':25}
    description = np.array(filename['Description'])
    indices = np.array([])
    kernel_size = 60
    for i in range(len(description)-1):
        if description[i] != description[i+1] and (description[i] == str('SW2') or description[i] == str('SPS2') or description[i] == str('CW')) and (description[i+1] == str('SW2') or description[i+1] == str('SPS2') or description[i+1] == str('CW')) and time[i+12000]-time[i] < 86400:
            indices = np.append(indices,i)
    kernel = np.ones(kernel_size)/kernel_size
    
    smoothing_array = np.zeros((len(indices),10800))
    time_array = np.zeros((len(indices),10800))
    delay_arr = np.zeros(len(indices))
    
    if isotope == str('O 17 Excess'):
        for i in range(len(indices)):
            kernel_size = 2000
            step_size = values[description[int(indices[i]+1)]]-values[description[int(indices[i])]]
            value = values[description[int(indices[i]+1)]]
            time_new = time[int(indices[i]):int(indices[i]+13500)]
            time_new = time_new-time[int(indices[i])]
            data_new = data[int(indices[i]):int(indices[i]+13500)]
            kernel = np.ones(kernel_size)/kernel_size
            data_new = np.convolve(data_new,kernel,mode = 'same')
            data_new = data_new[kernel_size-1:-1*(kernel_size)]
            time_new = time_new[kernel_size-1:-1*(kernel_size)]
            d_dT = np.diff(data_new)/np.diff(time_new)
            for j in range(kernel_size,len(data_new)-kernel_size):
                if np.abs(d_dT[j]) == np.max(np.abs(d_dT)):
                    break
            delay_arr[i] = time[j+int(indices[i])+kernel_size] - time[indices[i]]
            data_new = data_new[int(np.floor(j-300+kernel_size)):int(np.floor(j+kernel_size)+10500)]
            time_new = time_new[int(np.floor(j-300+kernel_size)):int(np.floor(j+kernel_size)+10500)]
            smoothing_array[i,:] = np.abs((data_new-value)/step_size)
            time_array[i,:] = time_new
    else:
        for i in range(len(indices)):
            step_size = values[description[int(indices[i]+1)]]-values[description[int(indices[i])]]
            value = values[description[int(indices[i]+1)]]
            time_new = time[int(indices[i]):int(indices[i]+11500)]
            time_new = time_new-time[int(indices[i])]
            data_new = data[int(indices[i]):int(indices[i]+11500)]
            kernel = np.ones(kernel_size)/kernel_size
            d_dT = np.diff(data_new)/np.diff(time_new)
            d_dT = np.convolve(d_dT,kernel,mode = 'same')
            d_dT = d_dT[kernel_size-1:-1*(kernel_size)]
            for j in range(kernel_size,len(data_new)-kernel_size):
                if np.abs(d_dT[j]) == np.max(np.abs(d_dT)):
                    break
            delay_arr[i] = time[j+int(indices[i])+kernel_size] - time[indices[i]]
            data_new = data_new[int(np.floor(j-300+kernel_size)):int(np.floor(j+kernel_size)+10500)]
            if isotope == str('Delta 17 O'):
                data_new = np.round(data_new,4)
            else:
                data_new = np.round(data_new,2)
            time_new = time_new[int(np.floor(j-300+kernel_size)):int(np.floor(j+kernel_size)+10500)]
            smoothing_array[i,:] = np.abs((data_new-value)/step_size)
            time_array[i,:] = time_new
    time_mean_array = np.zeros(10800)
    smoothing_mean_array = np.zeros(10800)
    smoothing_min_array = np.zeros(10800)
    smoothing_max_array = np.zeros(10800)
    mean_delay = np.mean(delay_arr)
    


    for i in range(10800):
        time_mean_array[i] = np.mean(time_array[:,i])
        smoothing_mean_array[i] = np.mean(smoothing_array[:,i])
        smoothing_min_array[i] = np.min(smoothing_array[:,i])
        smoothing_max_array[i] = np.max(smoothing_array[:,i])
    time = time_mean_array - mean_delay
    for i in range(len(time)):
        if time[i] >= 0:
            break
    time_index = i
    smoothing = {'mean':smoothing_mean_array,'min':smoothing_min_array,'max':smoothing_max_array}
   
    
    
    return(time,smoothing,mean_delay)
```
    
