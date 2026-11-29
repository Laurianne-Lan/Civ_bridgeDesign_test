import math
#person 1(Nora) calculates SFD,BMD, takes into account of the moving train

material = {
    "E": 4000,
    "mu": 0.2,
    "sigma_tens": 30,
    "sigma_comp": 6,
    "tau_max": 4,
    "tau_gmax": 2
}
#calculate section properties, stress, failure, fos
#use helper functions to break down the problem
rectangles={}#(b, h,y)
#input the geometry of the rectangles(sections) in the cross-section by hand
a=input("please enter the geometry of the rectangles from top to bottom in the following format: b, h, y_centroid")
i=1
while a !="end":
    b,h,y=map(float,a.split(","))
    #the dictionary keys are numbers that stands for a section
    #they will need to be identified through input to show which part of the cross-section they are
    rectangles[i]=(b,h,y)
    a=input("please enter the geometry of the rectangles in the following format: b, h, y_centroid")
    i+=1
def calculate_area(b,h):
    a=b*h
    return a
def calculate_centroid(rectangles):
    ay_t=0
    a_t=0
    for b,h,y in rectangles.values():
        a=calculate_area(b,h)
        a_t+=a
        ay_t += a * y
    y_bar=ay_t/a_t
    return y_bar

def calculate_I(rectangles,y_bar):
    I_t=0
    for rec in rectangles.values():
        b,h,y=rec
        I_self=float((b*h**3))/12
        A_self=calculate_area(b,h)
        d=abs(y-y_bar)
        i=I_self+(A_self*d**2)
        I_t+=i
    return I_t

def get_area_above_cut(b,h,y,y_cut):
    h1=y+h/2-y_cut
    A=calculate_area(b,h1)
    return A

def calculate_Q(rectangles, y_cut,y_bar):
    Q=0
    for rec in rectangles.values():
        b,h,y=rec
        #top edge
        y_top=y+h/2
        #bottom edge
        y_bot=y-h/2

        #above
        if y_bot>y_cut:
            A=calculate_area(b,h)
            d=y-y_bar
            Q+=A*d
        #below
        elif y_top<y_cut:
            pass
        #intersected
        else:
            A_cut=get_area_above_cut(b,h,y,y_cut)
            d_cut=float((y_top-y_cut))/2+y_cut-y_bar
            q_cut=A_cut*d_cut
            Q+=q_cut
    return abs(Q)
#assume that (M)max and (V)max are known
#h_total is the upper edge f the cross-section's coordinate, where y=0 at the bottom
def calculate_extreme_distances(h_total, y_bar):#y_top/y_bot--used when calculating max flextural stress
    y_top=h_total-y_bar
    y_bot=y_bar
    return y_top,y_bot
#1
#store all of the results
def calculate_section_properties(rectangles,y_glue):
    A_total=0
    h_total=0#the vertical height of the entire cross-section
    for b,h,y in rectangles.values():
        y_top=y+h/2
        if y_top>h_total:
            h_total=y_top
        A_total+=calculate_area(b,h)

    y_bar=calculate_centroid(rectangles)
    I=calculate_I(rectangles,y_bar)

    #Q at the neutral axis
    Q_na=calculate_Q(rectangles,y_bar,y_bar)
    #Q at the glue joint
    Q_glue=calculate_Q(rectangles,y_glue,y_bar)

    y_top,y_bot=calculate_extreme_distances(h_total,y_bar)

    return {
        "A_total":A_total,
        "h_total":h_total,
        "y_bar":y_bar,
        "I":I,
        "Q_na":Q_na,
        "Q_glue":Q_glue,
        "y_top":y_top,
        "y_bot":y_bot
    }
#helper functions--three kinds of stress: flexural*2+shear
def calculate_bending_stress_top(M,y_top,I):
    sigma_top=abs(M*y_top/I)
    return sigma_top
def calculate_bending_stress_bot(M,y_bot,I):
    sigma_bot=abs(M*y_bot/I)
    return sigma_bot
def calculate_shear_stress(V,Q,I,b_web):#b_web=2*t_web
    tau=abs((V*Q)/(I*b_web))
    return tau
def calculate_glue_stress(V,Q_glue,I,b_glue):#b_glue=2*b_tab
    tau_glue=abs((V*Q_glue)/(I*b_glue))
    return tau_glue
#2 calculate applied stress
b1,b2=input("enter in the format(b_web,b_glue):").split(",")
b_web=float(b1)
b_glue=float(b2)

def calculate_stresses(M,V,sect_properties,b_web,b_glue,buckling_dims):
    I=sect_properties["I"]
    y_top=sect_properties["y_top"]
    y_bot=sect_properties["y_bot"]
    Q_na=sect_properties["Q_na"]
    Q_glue=sect_properties["Q_glue"]
    #h_web_comp=buckling_dims["h_web_comp"]

    sigma_top=calculate_bending_stress_top(M,y_top,I)
    sigma_bot=calculate_bending_stress_bot(M,y_bot,I)
    #sigma_web_comp=calculate_bending_stress_top(M,h_web_comp,I)

    tau_web=calculate_shear_stress(V,Q_na,I,b_web)
    tau_glue=calculate_glue_stress(V,Q_glue,I,b_glue)

    return {
        "sigma_top":sigma_top,
        "sigma_bot":sigma_bot,
        "tau_web":tau_web,
        "tau_glue":tau_glue,
        #"sigma_web_comp":sigma_web_comp,
    }
#helper functions
#buckling
#critical--threshold value to becoming unstable, eg. buckle
#failure--limiting value where the strucute/material begins to fail, eg. fracture, yielding

# use the three k (4,0.425,6) values to indicate case1-3 of the restrained situation of the plate
def calculate_plate_buckling(E,k,mu,t,b):
    pi=math.pi
    sigma_cri=(k*pi**2*E/(12*(1-mu**2)))*((t/b)**2)
    return sigma_cri
#case 4 in plate buckling,k=5
#a is the spacing of diaphragms (stiffeners), input()
def calculate_shear_buckling(E,mu,t,h,a):
    pi=math.pi
    tau_cri=(5*pi**2*E/(12*(1-mu**2)))*((t/h)**2+(t/a)**2)
    return tau_cri
#no flexural failure
def calculate_moment_capacity(sigma_fail, I,y):
    M_fail=sigma_fail*I/abs(y)
    return M_fail
#no shear failure
def calculate_shear_capacity(tau_fail,I,b,Q):
    V_fail=tau_fail*I*b/Q
    return V_fail

#plate buckling is local buckling--need individual plate geometry
#t(thickness of the plate) is the smaller dimension, b(width) is the larger dimension
def input_buckling_dimensions(rectangles, y_bar,top_id, web_id):#id--index in rectangles
    # Extract top flange geometry
    b_top, h_top, y_top = rectangles[top_id]
    # Extract single web geometry
    b_web, h_web, y_web = rectangles[web_id]

    # Calculate thicknesses
    t_top = h_top
    t_web = b_web

    # Calculate web geometry
    y_web_upper = y_web + h_web / 2
    # case 3, where it is the section of the web that is above the na
    h_web_comp = y_web_upper - y_bar
    # h used in case 4(shear buckling)--the height of the entire web
    h_panel = h_web

    # Input geometry not contained in rectangles
    b_supported = float(input("Enter supported plate width (mm): "))
    b_overhang = float(input("Enter overhang width (mm): "))
    a_diaphragm = float(input("Enter diaphragm spacing (mm): "))

    # Store buckling dimensions
    buckling_dims = {
        "t_top": t_top,
        "t_web": t_web,
        "b_supported": b_supported,
        "b_overhang": b_overhang,
        "h_web_comp": h_web_comp,
        "h_panel": h_panel,
        "a_diaphragm": a_diaphragm
    }

    return buckling_dims

#3 Calculate the limiting capacities
#material are given--E,mu，material strengths:Tensile strength,Compressive strength,shear strength,Glue shear strength
def calculate_failure_capacities(material,buckling_dims,sect_properties,b_web,b_glue):
    E=material["E"]
    mu=material["mu"]
    sigma_tens=material["sigma_tens"]
    sigma_comp=material["sigma_comp"]
    tau_max=material["tau_max"]
    tau_gmax=material["tau_gmax"]

    #buckling dimentions
    t_top = buckling_dims["t_top"]
    t_web = buckling_dims["t_web"]

    b_supported = buckling_dims["b_supported"]
    b_overhang = buckling_dims["b_overhang"]

    h_web_comp = buckling_dims["h_web_comp"]
    h_panel = buckling_dims["h_panel"]

    a = buckling_dims["a_diaphragm"]

    #calculate critical buckling stresses
    #case 1
    sigma_cri_1=calculate_plate_buckling(E,4, mu,t_top,b_supported)
    #case 2
    sigma_cri_2=calculate_plate_buckling(E,0.425, mu,t_top,b_overhang)
    #case 3
    sigma_cri_3=calculate_plate_buckling(E,6,mu,t_web,h_web_comp)

    #case 4
    tau_cri_4=calculate_shear_buckling(E,mu,t_web,h_panel,a)

    # Step 4: Extract section properties
    I = sect_properties["I"]
    y_top = sect_properties["y_top"]
    y_bot = sect_properties["y_bot"]

    Q_NA = sect_properties["Q_na"]
    Q_glue = sect_properties["Q_glue"]

    capacities={
        "stress":{
            "sigma_tens": sigma_tens,
            "sigma_comp": sigma_comp,
            "tau_max": tau_max,
            "tau_gmax": tau_gmax,
            "sigma_cri_1": sigma_cri_1,
            "sigma_cri_2": sigma_cri_2,
            "sigma_cri_3": sigma_cri_3,
            "tau_cri_4": tau_cri_4
        },
        "moment":{
            "M_fail_tens": calculate_moment_capacity(sigma_tens, I, y_bot),

            "M_fail_comp": calculate_moment_capacity(sigma_comp, I, y_top),

            "M_fail_buck1": calculate_moment_capacity(sigma_cri_1, I, y_top),

            "M_fail_buck2": calculate_moment_capacity(sigma_cri_2, I, y_top),

            "M_fail_buck3": calculate_moment_capacity(sigma_cri_3, I, y_top),

        },
        "shear":{
            "V_fail_shear": calculate_shear_capacity(tau_max, I, b_web, Q_NA),

            "V_fail_glue": calculate_shear_capacity(tau_gmax, I, b_glue, Q_glue),

            "V_fail_buck4": calculate_shear_capacity(tau_cri_4, I, b_web, Q_NA)
        }
    }
    return capacities

#use min() to find the binding failure mode

#fos=capacity/demand
#helper function
def safe_divide(capacity,demand):
    if demand==0:
        return float("inf")
    fos=capacity/demand
    return fos

#4--calculate the fos at a particular positon x
#demand--actual applied stress(#2)
#capacities (#3)
def calculate_FOS(stresses,capacities):
    s=stresses
    c=capacities["stress"]

    FOS_dic={
        #assume that the moment is positive
        # where the top is compression, the bottom is tension
        "tension":safe_divide(c["sigma_tens"],s["sigma_bot"]),
        "compression":safe_divide(c["sigma_comp"],s["sigma_top"]),
        "shear":safe_divide(c["tau_max"],s["tau_web"]),
        "glue":safe_divide(c["tau_gmax"],s["tau_glue"]),
        "buckling1":safe_divide(c["sigma_cri_1"],s["sigma_top"]),
        "buckling2":safe_divide(c["sigma_cri_2"],s["sigma_top"]),
        "buckling3":safe_divide(c["sigma_cri_3"],s["sigma_top"]),
        "buckling4":safe_divide(c["tau_cri_4"],s["tau_web"]),

    }
    return FOS_dic

#5
def find_governing_failure(FOS_all, x):
    min_FOS = float("inf")
    failure_mode = None
    failure_x = None

    for mode in FOS_all:
        for i in range(len(FOS_all[mode])):
            fos = FOS_all[mode][i]
            if fos < min_FOS:
                min_FOS = fos
                failure_mode = mode
                failure_x = x[i]
    return {
        "min_FOS": min_FOS,
        "failure_mode": failure_mode,
        "failure_x": failure_x
    }
#6
#minimal factor of safety in the 8 fos above
#p_ref:reference train load--from person1 (Nora)
#fos=sigma_fail/sigma_applied=P_fail/P_ref
def estimate_failure_load(min_FOS, P_ref):
    P_fail=min_FOS * P_ref
    return P_fail

if __name__ == "__main__":
    # From Person 1
    #x should be a list of the positions
    x = ...
    #lists of M and V at different positons
    M_env = ...
    V_env = ...
    #reference train load
    P_ref = ...

    #vertical coordinate of the glue point
    y_glue = float(input("Enter glue joint height (mm): "))
    #need to know the local dimension of plates
    top_id = int(input("Enter the rectangle ID of the top flange: "))#case 1&2
    web_id = int(input("Enter the rectangle ID of a single web: "))#case 3&4

    # Calculate section properties once-#1
    sect_properties = calculate_section_properties(rectangles, y_glue)
    # Calculate buckling dimensions once
    buckling_dims = input_buckling_dimensions(rectangles,sect_properties["y_bar"],top_id,web_id)
    # Calculate capacities once-#3
    capacities = calculate_failure_capacities(material, buckling_dims,sect_properties, b_web, b_glue)

    # Store FOS values along the different positioins of the bridge
    #a dictionary of lists
    FOS_all = {
        "tension": [],
        "compression": [],
        "shear": [],
        "glue": [],
        "buckling1": [],
        "buckling2": [],
        "buckling3": [],
        "buckling4": []
    }

    # Calculate applied stresses and FOS at each x
    #interate through the length of the bridge
    for i in range(len(x)):
        M = M_env[i]
        V = V_env[i]
        stresses = calculate_stresses(M, V, sect_properties,b_web, b_glue, buckling_dims)
        #4
        FOS_dic = calculate_FOS(stresses, capacities)
        for mode in FOS_dic:
            FOS_all[mode].append(FOS_dic[mode])
    # Find governing failure-#5
    governing = find_governing_failure(FOS_all, x)

    # Estimate failure load-#6
    P_failure = estimate_failure_load(governing["min_FOS"], P_ref)

    # Print results
    print("Section properties:", sect_properties)
    print("Failure capacities:", capacities)
    print("Minimum FOS:", governing["min_FOS"])
    print("Failure mode:", governing["failure_mode"])
    print("Failure location:",governing["failure_x"], "mm")
    print("Estimated failure load:",P_failure, "N")





