#ifdef NG_PYTHON

#include <core/python_ngcore.hpp>

#include <iostream>
#include <sstream>

template <typename T>
py::object MoveToNumpy(std::vector<T>& vec)
{
  auto newvec = new std::vector<T>();
  std::swap(*newvec, vec);
  py::capsule capsule(newvec, [](void *v) noexcept { delete reinterpret_cast<std::vector<T>*>(v); });
  return py::ndarray<py::numpy, T, py::ndim<1>>(newvec->data(), { newvec->size() }, capsule).cast();
}

namespace nanobind {
template<typename T>
bool CheckCast( py::handle obj ) {
  T tmp;
  return py::try_cast<T>(obj, tmp);
}
}

struct NGDummyArgument {};

inline void NOOP_Deleter(void *) { ; }

namespace netgen
{

  //////////////////////////////////////////////////////////////////////
  // Lambda to function pointer conversion
  template <typename Function>
  struct function_traits
    : public function_traits<decltype(&Function::operator())> {};

  template <typename ClassType, typename ReturnType, typename... Args>
  struct function_traits<ReturnType(ClassType::*)(Args...) const> {
    typedef ReturnType (*pointer)(Args...);
    typedef ReturnType return_type;
  };

  template <typename Function>
  typename function_traits<Function>::pointer
  FunctionPointer (const Function& lambda) {
    return static_cast<typename function_traits<Function>::pointer>(lambda);
  }

} // namespace netgen

#endif
