#include "utility/Vector.h"


#define instantiate(Type)                                                     \
    template<> class Type<double>;                                            \
    template<> class Type<Vector>