# List test files to compile here
TEST_SRC= test_linalg.f90 test_read.f90 test_sort.f90

TEST_EXEC= $(TEST_SRC:.f90=)

all: $(TEST_EXEC)

# Dependencies for each executable (specify only name - will prepend path later)
test_linalg_OBJS = common.o linalg.o linalg_$(LATYPE).o basis.o
test_read_OBJS = common.o linalg.o linalg_$(LATYPE).o basis.o mo.o
test_sort_OBJS = common.o linalg.o linalg_$(LATYPE).o basis.o mo.o

# Compile each test file
%: %.f90
	$(F90) $(FFLAGS) $(LINALG_FLAGS) -I../src $(addprefix ../src/,$($@_OBJS) ) $< -o $@

clean:
	rm -f $(TEST_EXEC)
