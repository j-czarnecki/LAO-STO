#######################################
########### Dependencies ##############
#######################################

$(OBJ_DIR)/integrate/src/local_integrand.o: $(OBJ_DIR)/input_output/src/logger.o \
                                            $(OBJ_DIR)/physical/src/hamiltonians.o \
                                            $(OBJ_DIR)/physical/src/neighbours.o \
                                            $(OBJ_DIR)/physical/src/parameters.o \
                                            $(OBJ_DIR)/physical/src/utilities.o \
                                            $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/integrate/src/integrate.o: $(OBJ_DIR)/input_output/src/logger.o \
                                      $(OBJ_DIR)/integrate/src/local_integrand.o \
                                      $(OBJ_DIR)/physical/src/neighbours.o \
                                      $(OBJ_DIR)/physical/src/parameters.o \
                                      $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/hamiltonians.o: $(OBJ_DIR)/physical/src/neighbours.o \
                                        $(OBJ_DIR)/physical/src/parameters.o \
                                        $(OBJ_DIR)/physical/src/utilities.o \
                                        $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/utilities.o: $(OBJ_DIR)/input_output/src/logger.o \
                                     $(OBJ_DIR)/physical/src/parameters.o \
                                     $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/parameters.o:

$(OBJ_DIR)/input_output/src/reader.o: $(OBJ_DIR)/input_output/src/logger.o \
                                      $(OBJ_DIR)/physical/src/interaction_factory.o \
                                      $(OBJ_DIR)/physical/src/neighbours.o \
                                      $(OBJ_DIR)/physical/src/parameters.o \
                                      $(OBJ_DIR)/physical/src/utilities.o \
                                      $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/input_output/src/writers.o: $(OBJ_DIR)/input_output/src/reader.o \
                                       $(OBJ_DIR)/physical/src/neighbours.o \
                                       $(OBJ_DIR)/physical/src/parameters.o \
                                       $(OBJ_DIR)/physical/src/utilities.o \
                                       $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/input_output/src/logger.o:

$(OBJ_DIR)/types/types.o: $(OBJ_DIR)/physical/src/parameters.o

$(OBJ_DIR)/physical/src/interaction_factory.o: $(OBJ_DIR)/input_output/src/logger.o \
                                               $(OBJ_DIR)/physical/src/parameters.o \
                                               $(OBJ_DIR)/physical/src/utilities.o \
                                               $(OBJ_DIR)/types/types.o

$(OBJ_DIR)/physical/src/neighbours.o:

$(OBJ_DIR)/integrate/test/test_profiling.o: $(OBJ_DIR)/input_output/src/reader.o \
                                            $(OBJ_DIR)/integrate/src/local_integrand.o \
                                            $(OBJ_DIR)/physical/src/neighbours.o \
                                            $(OBJ_DIR)/physical/src/utilities.o \
                                            $(OBJ_DIR)/types/types.o
