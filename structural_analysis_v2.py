import math

material = {
   "E": 4000,
   "mu": 0.2,
   "sigma_tens": 30,
   "sigma_comp": 6,
   "tau_max": 4,
   "tau_gmax": 2
}
section_properties = {
    "A_total": ...,
    "y_bar": ...,
    "z_bar": ...,
    "I": ...,
    "I_yy": ...,
    "I_yz": ...,
    "Q_na": ...,
    "Q_glue": ...,
    "y_top": ...,
    "y_bot": ...
}
rectangles={}
inclined_plates={}#(length,thickness,angle,y_centroid,z_centroid)

#calculate section properties, stress, failure, fos
#use helper functions to break down the problem
# [CHANGED] Manual geometry input moved into standalone main below.
def calculate_area(b,h):
   a=b*h
   return a
def calculate_centroid(rectangles,inclined_plates):
   ay_t=0
   a_t=0
   #horizontal and vertical rectangles
   for b,h,y in rectangles.values():
       a=calculate_area(b,h)
       a_t+=a
       ay_t += a * y

    #inclined plates
   for l,t,cita,y,z in inclined_plates.values():
       a=calculate_area(l,t)
       a_t+=a
       ay_t+=a * y

   y_bar=ay_t/a_t
   return y_bar


def calculate_I(rectangles,inclined_plates,y_bar):
   I_t=0
   #assume the axis is horizontal, z-direction
   for rec in rectangles.values():
       b,h,y=rec
       I_self=float((b*h**3))/12
       A_self=calculate_area(b,h)
       d=abs(y-y_bar)
       i=I_self+(A_self*d**2)
       I_t+=i

    #inclined plates-also choose I in z-direction (I_z)
   for l, t, cita,y,z in inclined_plates.values():
       properties=calculate_inclined_plate_properties(l,t,cita,y,z)
       I_self=properties["I_z"]
       A_self=properties["A"]
       d=y-y_bar
       i=I_self+(A_self*d**2)
       I_t+=i

   return I_t

def get_area_above_cut(b,h,y,y_cut):
   h1=y+h/2-y_cut
   A=calculate_area(b,h1)
   return A
def get_inclined_area_above_cut(l,t,cita,y,y_cut):
    #vertical projection
    h=l*abs(math.sin(cita))
    y_upper=y+h/2
    y_lower=y-h/2

    #entire plate above cut
    if y_cut<=y_lower:
        A_cut=calculate_area(l,t)
        y_cut_centroid=y

    #entire plate below cut
    elif y_cut>y_upper:
        A_cut=0
        y_cut_centroid=0

    #the cut intercepts the plate
    else:
        h=y_upper-y_cut
        l_cut=h/abs(math.sin(cita))
        A_cut=calculate_area(l_cut,t)
        y_cut_centroid=(y_upper+y_cut)/2

    return A_cut,y_cut_centroid


def calculate_Q(rectangles, inclined_plates,y_cut,y_bar):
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
#inclined plates
   for l,t,cita,y,z in inclined_plates.values():
       A_cut,y_cut_centroid=get_inclined_area_above_cut(l,t,cita,y,y_cut)
       d=y_cut_centroid-y_bar
       Q+=A_cut*d

   return abs(Q)
#assume that (M)max and (V)max are known
#h_total is the upper edge f the cross-section's coordinate, where y=0 at the bottom
def calculate_extreme_distances(h_total, y_bar):#y_top/y_bot--used when calculating max flextural stress
   y_top=h_total-y_bar
   y_bot=y_bar
   return y_top,y_bot
#new_v
#y is the vertical coordinate
#z is the horizontal coordinate
#the angle of the left and right arm should have opposite signs--to cancel out the product of inertia
#l-length, t-thickness, cita-angle
def calculate_inclined_plate_properties(l, t,cita,centroid_y, centroid_z):
    A=l*t

    I_z=(t*l**3*math.sin(cita)**2+l*t**3*math.cos(cita)**2)/12
    I_y=(t*l**3*math.cos(cita)**2+l*t**3*math.sin(cita)**2)/12

    #product of inertia
    I_yz=((t*l**3-l*t**3)*math.sin(cita)*math.cos(cita))/12

    v_plate_properties={
        "A":A,
        "centroid_y": centroid_y,
        "centroid_z": centroid_z,
        "I_z":I_z,
        "I_y":I_y,
        "I_yz":I_yz
    }
    return v_plate_properties


#1_new_v
#store all of the results
def calculate_section_properties(rectangles,inclined_plates,y_glue):
   A_total=0
   h_total=0#the vertical height of the entire cross-section
   for b,h,y in rectangles.values():
       y_top=y+h/2
       if y_top>h_total:
           h_total=y_top
       A_total+=calculate_area(b,h)
   for l,t,cita,y,z, in inclined_plates.values():
    A_total+=calculate_area(l,t)
    h_v = l * abs(math.sin(cita)) + t * abs(math.cos(cita))
    h_total = max(h_total, y + h_v / 2)

#properties = calculate_inclined_plate_properties(l,t,cita, y,z)
#I_y = properties["I_y"]
#I_yz = properties["I_yz"]

   y_bar=calculate_centroid(rectangles,inclined_plates)
   I=calculate_I(rectangles,inclined_plates,y_bar)

   #Q at the neutral axis
   Q_na=calculate_Q(rectangles,inclined_plates,y_bar,y_bar)
   #Q at the glue joint
   Q_glue=calculate_Q(rectangles,inclined_plates,y_glue,y_bar)

   y_top,y_bot=calculate_extreme_distances(h_total,y_bar)

   return {
       "A_total":A_total,
       "h_total":h_total,
       "y_bar":y_bar,
       "I":I,
       #"I_y":I_y,
       #"I_yz":I_yz,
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
def calculate_v_bending_stress(M,I,y_bar,inclined_plates):
    #assume it is compression since assuming the top is in compression
    sigma_v_comp=0
    for l,t,cita,y,z in inclined_plates.values():
        h_v=l*abs(math.sin(cita))+t*abs(math.cos(cita))
        v_y_max=y+h_v/2
        v_y_min=y-h_v/2
        #tension is positive, compression negative
        sigma_upper = -M * (v_y_max - y_bar) / I
        sigma_lower = -M * (v_y_min - y_bar) / I
        # Maximum compressive stress magnitude
        sigma_comp=max(0,-sigma_upper,-sigma_lower)

        sigma_v_comp = max(sigma_v_comp, sigma_comp)
    return sigma_v_comp

def calculate_v_compression_distance(inclined_plates,y_bar):
    if not inclined_plates:
        return None
    c_v_comp=0
    for l,t,cita,y,z in inclined_plates.values():
        h_v = l * abs(math.sin(cita)) + t * abs(math.cos(cita))
        v_y_max = y + h_v / 2
        c_v_comp=max(c_v_comp,v_y_max-y_bar)
    return c_v_comp

#def calculate_shear_distribution(V,section_properties,section_config,shear_model):

#2 calculate applied stress
# [CHANGED] Widths are passed as function arguments.
def calculate_stresses(M,V,sect_properties,b_web,b_glue,buckling_dims,inclined_plates=None):
   I=sect_properties["I"]
   y_top=sect_properties["y_top"]
   y_bot=sect_properties["y_bot"]
   y_bar=sect_properties["y_bar"]
   Q_na=sect_properties["Q_na"]
   Q_glue=sect_properties["Q_glue"]
   #h_web_comp=buckling_dims["h_web_comp"]

   sigma_top=calculate_bending_stress_top(M,y_top,I)
   sigma_bot=calculate_bending_stress_bot(M,y_bot,I)
   #sigma_web_comp=calculate_bending_stress_top(M,h_web_comp,I)

   #compressive bending stress in V plates
   sigma_v_comp=calculate_v_bending_stress(M,I,y_bar,inclined_plates)

   tau_web=calculate_shear_stress(V,Q_na,I,b_web)
   tau_glue=calculate_glue_stress(V,Q_glue,I,b_glue)

   return {
       "sigma_top":sigma_top,
       "sigma_bot":sigma_bot,
       "sigma_v_comp":sigma_v_comp,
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
   # [CHANGED] Zero width means this plate mode is absent.
   if b == 0:
      return float("inf")
   if b < 0 or t <= 0:
      raise ValueError("Invalid plate dimensions")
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
   # [CHANGED] Zero first moment means zero shear demand at this cut.
   if Q == 0:
      return float("inf")
   V_fail=tau_fail*I*b/Q
   return V_fail

def calculate_v_buckling_dimensions(inclined_plates,y_bar,a_diaphragm):
    # No V-brace in the current section
    if not inclined_plates:
        return None
    #only one V arm needs to be considered--symmetric
    for l,t,cita,y,z in inclined_plates.values():
        h=l*abs(math.sin(cita))
        y_upper=y+h/2
        y_lower=y-h/2
        #vertical height of the compressed region
        h_v_comp=max(0,y_upper-max(y_bar,y_lower))
        l_v_comp=h_v_comp/abs(math.sin(cita))
        return {
            "l":l,
            "t":t,
            "h_v_comp":h_v_comp,
            "l_v_comp":l_v_comp,
            "a":a_diaphragm
        }#since there are only two v-plates--exist after the first loop

#plate buckling is local buckling--need individual plate geometry
#t(thickness of the plate) is the smaller dimension, b(width) is the larger dimension
# [CHANGED] Accept geometry parameters instead of prompting.
def calculate_buckling_dimensions(rectangles, y_bar,top_id, web_id, b_supported, b_overhang, a_diaphragm,inclined_plates):#id--index in rectangles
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
   h_web_comp = max(0, y_web_upper - y_bar) # [CHANGED] No compressed web if below NA
   # h used in case 4(shear buckling)--the height of the entire web
   h_panel = h_web

   v_dims=calculate_v_buckling_dimensions(inclined_plates,y_bar,a_diaphragm)

   # Store buckling dimensions
   buckling_dims = {
       "t_top": t_top,
       "t_web": t_web,
       "b_supported": b_supported,
       "b_overhang": b_overhang,
       "h_web_comp": h_web_comp,
       "h_panel": h_panel,
       "a_diaphragm": a_diaphragm,
       "v_dims": v_dims
   }
   return buckling_dims

#which K should be chosen?
def calculate_v_buckling_capacity(material,v_dims,k_v,b_v_model):
    # No V-brace
    if v_dims is None:
        return None
    # No compression region under the assumed bending
    if v_dims["l_v_comp"] <= 0:
        return None
    # Buckling model has not been confirmed
    if k_v is None or b_v_model is None:
        return None
    E = material["E"]
    mu = material["mu"]
    t_v = v_dims["t"]
    if k_v <= 0 or b_v_model <= 0:
        raise ValueError("Invalid V-arm buckling parameters.")
    sigma_cri_v = calculate_plate_buckling(E, k_v, mu, t_v, b_v_model)
    return sigma_cri_v


#3 Calculate the limiting capacities
#material are given--E,mu，material strengths:Tensile strength,Compressive strength,shear strength,Glue shear strength
def calculate_failure_capacities(material,buckling_dims,sect_properties,b_web,b_glue,k_v,b_v_model,inclined_plates):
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
   #v
   sigma_cri_v=calculate_v_buckling_capacity(material,buckling_dims["v_dims"],k_v,b_v_model)

   # Step 4: Extract section properties
   I = sect_properties["I"]
   y_top = sect_properties["y_top"]
   y_bot = sect_properties["y_bot"]

   Q_NA = sect_properties["Q_na"]
   Q_glue = sect_properties["Q_glue"]

   #v_plate compression dist
   c_v_comp=calculate_v_compression_distance(inclined_plates,sect_properties["y_bar"])
   #moment capacity for v_plate
   M_fail_buckv=None
   if(sigma_cri_v is not None and c_v_comp is not None and c_v_comp > 0):
       M_fail_buckv=calculate_moment_capacity(sigma_cri_v,I,c_v_comp)

   capacities={
       "stress":{
           "sigma_tens": sigma_tens,
           "sigma_comp": sigma_comp,
           "tau_max": tau_max,
           "tau_gmax": tau_gmax,
           "sigma_cri_1": sigma_cri_1,
           "sigma_cri_2": sigma_cri_2,
           "sigma_cri_3": sigma_cri_3,
           "tau_cri_4": tau_cri_4,
           "sigma_cri_v":sigma_cri_v
       },
       "moment":{
           "M_fail_tens": calculate_moment_capacity(sigma_tens, I, y_bot),

           "M_fail_comp": calculate_moment_capacity(sigma_comp, I, y_top),

           "M_fail_buck1": calculate_moment_capacity(sigma_cri_1, I, y_top),

           "M_fail_buck2": calculate_moment_capacity(sigma_cri_2, I, y_top),

            # [REVIEW] Original y_top convention retained; confirm Case 3 with course notes.
           "M_fail_buck3": calculate_moment_capacity(sigma_cri_3, I, y_top),

           "M_fail_buckv":M_fail_buckv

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
   # [CHANGED] Treat numerical roundoff near zero as zero stress.
   if abs(demand) < 1e-12:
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
   if c["sigma_cri_v"] is not None and s["sigma_v_comp"] is not None:
       FOS_dic["buckling_v"]=safe_divide(c["sigma_cri_v"],s["sigma_v_comp"])

   return FOS_dic


#5
def find_governing_failure(FOS_all, x):
   min_FOS = float("inf")
   failure_mode = None
   failure_x = None

   for mode,values in FOS_all.items():
       if len(values) != len(x):
           raise ValueError(f"{mode}: FOS values do not match x positions")
       #use enumerate to get the index and value
       for i, fos in enumerate(values):
           if fos is None:
               continue
            #not a number
           if math.isnan(fos):
               continue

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
    y_glue = ...
    # inclined plates:(length, thickness, angle, centroid_y, centroid_z)
    base_properties = calculate_section_properties(rectangles, {}, y_glue)

    # Section properties including the V-brace
    sect_properties = calculate_section_properties(rectangles, inclined_plates, y_glue)
