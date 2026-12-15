# Build lorene-export against a built LORENE (HOME_LORENE: its root directory, with Lib/liblorene_export.a,
# Lib/liblorene.a and its local_settings). See the guide, "Importing LORENE data".
#
#   make HOME_LORENE=/path/to/Lorene

ifndef HOME_LORENE
$(error set HOME_LORENE to the root of a built LORENE)
endif

include $(HOME_LORENE)/local_settings

# the Fortran part of LORENE is optional (Bin_NS does not need it): without it, two stand-ins fill its place
ifneq ($(wildcard $(HOME_LORENE)/Lib/liblorenef77.a),)
F77LIB = -llorenef77
STUBS =
else
F77LIB =
STUBS = f77_stubs.C
endif

lorene-export: lorene_export.C $(STUBS)
	$(CXX) $(CXXFLAGS) -I$(HOME_LORENE)/Export/C++/Include $(INC) -o $@ lorene_export.C $(STUBS) \
	  -L$(HOME_LORENE)/Lib -llorene_export -llorene $(F77LIB) $(LIB_LAPACK) $(LIB_GSL) $(LIB_CXX)

clean:
	rm -f lorene-export

.PHONY: clean
