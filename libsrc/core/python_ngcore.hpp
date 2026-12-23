#ifndef NETGEN_CORE_PYTHON_NGCORE_HPP
#define NETGEN_CORE_PYTHON_NGCORE_HPP

#include "ngcore_api.hpp" // for operator new

#include <optional>
#include <set>
// X11 macros (X.h via the Tk/OpenGL headers of the gui) clash with nanobind identifiers
#undef Bool
#undef None
#undef Status
#undef Complex
#include <nanobind/nanobind.h>
#include <nanobind/operators.h>
#include <nanobind/trampoline.h>
#include <nanobind/make_iterator.h>
#include <nanobind/eval.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/unique_ptr.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/string_view.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/list.h>
#include <nanobind/stl/map.h>
#include <nanobind/stl/set.h>
#include <nanobind/stl/pair.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/stl/optional.h>
#include <nanobind/stl/variant.h>
#include <nanobind/stl/function.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/filesystem.h>

#include <functional>
#include <memory>
#include <sstream>

// shared_ptr caster (replaces <nanobind/stl/shared_ptr.h>, which must not be included):
// implicit conversions stay enabled for shared_ptr arguments (pybind11 behaviour), and
// weak_from_this() may refer to a virtual base (enable_shared_from_this_virtual)
namespace ngcore::detail
{
  struct py_deleter
  {
    void operator() (void *) noexcept
    {
      if (nanobind::detail::cleanup_guard guard{})
        Py_DECREF(o);
    }
    PyObject * o;
  };

  template <typename T>
  inline NB_NOINLINE std::shared_ptr<T> shared_from_python (T * ptr, nanobind::handle h) noexcept
  {
    if (ptr)
      return std::shared_ptr<T>(ptr, py_deleter{ h.inc_ref().ptr() });
    return std::shared_ptr<T>(nullptr);
  }

  inline NB_NOINLINE void shared_from_cpp (std::shared_ptr<void> && ptr, PyObject * o) noexcept
  {
    NB_CALL(keep_alive_ptr)(NB_CTX, o, new std::shared_ptr<void>(std::move(ptr)),
                            [](void * p) noexcept { delete (std::shared_ptr<void> *) p; });
  }
}

NAMESPACE_BEGIN(NB_NAMESPACE)
NAMESPACE_BEGIN(detail)
// python and numpy complex numbers (numpy complex scalars convert with __float__,
// dropping the imaginary part with a warning only)
inline bool ngs_is_complex_number (PyObject * o) noexcept
{
  if (PyComplex_Check(o)) return true;
  // leaked on purpose: no decref after interpreter shutdown
  static PyObject * np_complex = nullptr;
  if (!np_complex)
    {
      static PyObject * np_name = PyUnicode_InternFromString("numpy");
      PyObject * np = PyImport_GetModule(np_name);  // not imported: no numpy object
      if (!np)
        {
          PyErr_Clear();
          return false;
        }
      np_complex = PyObject_GetAttrString(np, "complexfloating");
      Py_DECREF(np);
      if (!np_complex)
        {
          PyErr_Clear();
          return false;
        }
    }
  int res = PyObject_IsInstance(o, np_complex);
  if (res < 0) PyErr_Clear();
  return res == 1;
}

// real numbers never convert from complex numbers, so double/complex overloads
// dispatch on the type for numpy scalars as well
template <typename T>
struct ngs_float_caster
{
  NB_TYPE_CASTER(T, const_name("float"))

  bool from_python (handle src, uint32_t flags, cleanup_list * cleanup) noexcept
  {
    if (!PyFloat_CheckExact(src.ptr()) && (flags & cast_flags::convert) && ngs_is_complex_number(src.ptr()))
      return false;
    if constexpr (std::is_same_v<T, double>)
      return NB_CALL(load_f64)(NB_CTX_C(cleanup), src.ptr(), flags, &value);
    else
      return NB_CALL(load_f32)(NB_CTX_C(cleanup), src.ptr(), flags, &value);
  }
  static handle from_cpp (T src, rv_policy, cleanup_list *) noexcept
  {
    return PyFloat_FromDouble((double) src);
  }
};
template <> struct type_caster<double> : ngs_float_caster<double> { };
template <> struct type_caster<float> : ngs_float_caster<float> { };

template <typename T> struct type_caster<std::shared_ptr<T>>
{
  static constexpr bool IsClass = true;
  using Caster = make_caster<T>;
  using Td = std::decay_t<T>;

  NB_TYPE_CASTER(std::shared_ptr<T>, Caster::Name)

  static_assert(is_base_caster_v<Caster>,
                "shared_ptr<T> requires T to be bound with nanobind::class_");

  bool from_python (handle src, uint32_t flags, cleanup_list * cleanup) noexcept
  {
    Caster caster;
    if (!caster.from_python(src, flags, cleanup))
      return false;

    Td * ptr = caster.operator Td *();
    if constexpr (has_shared_from_this_v<T>)
      {
        if (ptr)
          {
            ft_object_guard guard(src);
            if (auto sp = ptr->weak_from_this().lock())
              {
                value = std::shared_ptr<T>(std::move(sp), ptr);
                return true;
              }
          }
        value = ngcore::detail::shared_from_python(ptr, src);
      }
    else
      value = std::static_pointer_cast<T>(ngcore::detail::shared_from_python(static_cast<void *>(ptr), src));
    return true;
  }

  static handle from_cpp (const Value & value, rv_policy, cleanup_list * cleanup) noexcept
  {
    bool is_new = false;
    Td * ptr = (Td *) value.get();
    const std::type_info * type = &typeid(Td);

    constexpr bool has_type_hook = !std::is_base_of_v<std::false_type, type_hook<Td>>;
    if constexpr (has_type_hook)
      type = type_hook<Td>::get(ptr);

    const std::type_info * type_p = nullptr;
    handle result;
    if constexpr (std::is_polymorphic_v<Td>)
      if (!has_type_hook && ptr)
        {
          type_p = &typeid(*ptr);
          // nanobind would register the dynamic type with the static pointer: if the
          // object does not start at ptr, use the most derived pointer or the static type
          if (void * mptr = dynamic_cast<void *>(ptr); mptr != (void *) ptr)
            {
              result = NB_CALL(nb_type_put)(NB_CTX_C(cleanup), type_p, nullptr, mptr,
                                            rv_policy::reference, cleanup, &is_new);
              type_p = nullptr;
            }
        }

    if (!result)
      result = NB_CALL(nb_type_put)(NB_CTX_C(cleanup), type, type_p, ptr,
                                    rv_policy::reference, cleanup, &is_new);
    if (is_new)
      {
        std::shared_ptr<void> pp;
        if constexpr (std::is_const_v<T>)
          pp = std::static_pointer_cast<void>(std::const_pointer_cast<Td>(value));
        else
          pp = std::static_pointer_cast<void>(value);
        ngcore::detail::shared_from_cpp(std::move(pp), result.ptr());
      }
    return result;
  }
};
NAMESPACE_END(detail)
NAMESPACE_END(NB_NAMESPACE)

#include "array.hpp"
#include "table.hpp"
#include "archive.hpp"
#include "flags.hpp"
#include "ngcore_api.hpp"
#include "ng_mpi.hpp"

// The binding code keeps the alias "py" from the pybind11 days, it now refers to nanobind.
namespace py = nanobind;
using namespace nanobind::literals;

namespace nanobind::detail
{
  // generic python objects accept None as argument (pybind11 behaviour)
  template <> struct has_arg_defaults<nanobind::object> : std::true_type { };
  template <> struct has_arg_defaults<nanobind::handle> : std::true_type { };
  // pointer arguments accept None (nullptr) like in pybind11; NGSolve rejects None for
  // shared_ptr arguments (NGS_PYTHON_NONNULL_ARGS), add-ons keep the default
  template <typename T> struct has_arg_defaults<T*> : std::true_type { };
#ifndef NGS_PYTHON_NONNULL_ARGS
  template <typename T> struct has_arg_defaults<std::shared_ptr<T>> : std::true_type { };
#endif
}

namespace nanobind
{
  // builtin exceptions from std::string messages
  inline builtin_exception index_error (const std::string & what) { return index_error(what.c_str()); }
  inline builtin_exception value_error (const std::string & what) { return value_error(what.c_str()); }
  inline builtin_exception type_error (const std::string & what) { return type_error(what.c_str()); }
  inline builtin_exception key_error (const std::string & what) { return key_error(what.c_str()); }
  inline builtin_exception attribute_error (const std::string & what) { return attribute_error(what.c_str()); }
  inline builtin_exception stop_iteration (const std::string & what) { return stop_iteration(what.c_str()); }

  // iterator without explicit scope: the iterator type is installed in pyngcore
  // under a name derived from the C++ iterator type. Elements are references
  // into the container (pybind11 behaviour), not copies.
  template <rv_policy::value Policy = rv_policy::reference_internal_v, typename Iterator, typename Sentinel>
  auto make_iterator (Iterator first, Sentinel last)
  {
    static std::string name = [] ()
    {
      std::string n = "iterator_" + std::string(typeid(Iterator).name());
      for (auto & c : n)
        if (!isalnum(c)) c = '_';
      return n;
    } ();
    return make_iterator<Policy>(module_::import_("pyngcore"), name.c_str(), first, last);
  }

  // len() of an item/attribute accessor
  template <typename Impl>
  size_t len (const detail::accessor<Impl> & a) { return len(handle(object(a))); }

  // pybind11-style checked extraction: extract<T>(obj).check() / extract<T>(obj)()
  template <typename T>
  struct extract
  {
    handle obj;
    using TT = std::remove_cv_t<std::remove_reference_t<T>>;
    // as in pybind11, list and tuple accept any sequence (converted)
    static constexpr bool is_seq = std::is_same_v<TT, list> || std::is_same_v<TT, tuple>;
    extract (handle aobj) : obj(aobj) { }
    bool check ()
    {
      if constexpr (is_seq)
        return PySequence_Check(obj.ptr());
      else
        {
          TT tmp;
          return try_cast<TT>(obj, tmp);
        }
    }
    T operator() ()
    {
      if constexpr (is_seq)
        {
          PyObject * res = std::is_same_v<TT, list> ? PySequence_List(obj.ptr()) : PySequence_Tuple(obj.ptr());
          if (!res)
            throw python_error();
          return steal<TT>(res);
        }
      else
        return cast<T>(obj);
    }
  };
}

namespace ngcore
{
  // nanobind keeps its state pointer (nanobind::detail::internals) as a hidden
  // variable per shared library. NB_MODULE sets it for the module only, every
  // other library using nanobind registers its own copy here (static
  // registration below, one per translation unit) and gets it assigned as soon
  // as a module is initialized (NanobindModuleInit in the NB_MODULE body).
  NGCORE_API void RegisterNanobindInternals (nanobind::detail::nb_internals ** p);
  NGCORE_API void SetNanobindInternals (nanobind::detail::nb_internals * value);
  inline void NanobindModuleInit ()
  {
    SetNanobindInternals(nanobind::detail::internals);
    // global objects (geometries, trafos, ...) are kept alive until exit by design
    nanobind::set_leak_warnings(false);
  }

  namespace
  {
    struct NanobindDSORegistration
    {
      NanobindDSORegistration () { RegisterNanobindInternals(&nanobind::detail::internals); }
    };
    [[maybe_unused]] NanobindDSORegistration nanobind_dso_registration;
  }

  // module object for bindings created in a plain shared library (run-time compiled code)
  inline py::module_ NewPyModule (const char * name)
  {
    auto m = py::steal<py::module_>(PyModule_New(name));
    if (!m.is_valid()) throw py::python_error();
    return m;
  }

  NGCORE_API extern bool (*NG_MPI_CommFromMPI4Py)(py::handle, NG_MPI_Comm &);
  NGCORE_API extern py::handle (*NG_MPI_CommToMPI4Py)(NG_MPI_Comm);

  // start, step and length of a python slice on a container of size len
  inline std::tuple<size_t,size_t,size_t> InitSlice (const py::slice & inds, size_t len)
  {
    auto [start, stop, step, n] = inds.compute(len);
    return { size_t(start), size_t(step), n };
  }

  inline std::string PyStr (py::handle h)
  {
    return py::str(h).c_str();
  }

  // element types that are exported as buffer-protocol arrays (ExportArray) and
  // therefore are not converted from/to python lists by the Array type caster
  // (the types pybind11 has a format_descriptor for: arithmetic, complex, enums and POD structs)
  template <typename T>
  struct IsPyBufferElement
    : std::bool_constant<std::is_arithmetic_v<T>
                         || std::is_same_v<T, std::complex<double>>
                         || std::is_same_v<T, std::complex<float>>
                         || std::is_enum_v<T>
                         || (std::is_standard_layout_v<T> && std::is_trivially_copyable_v<T>
                             && !std::is_pointer_v<T> && !std::is_array_v<T>)> { };

  // Conversions between C++ objects and python for pickling (PyArchive)
  // and for std::any values in Flags. Registered per type by
  // RegisterPyArchiveCaster<T>(), typically next to its py::class_.
  namespace detail
  {
    struct PyArchiveCasters
    {
      py::object (*shared_to_py)(std::shared_ptr<void>) = nullptr;
      std::shared_ptr<void> (*py_to_shared)(py::handle) = nullptr;
      py::object (*any_to_py)(const std::any&) = nullptr;
      std::any (*py_to_any)(py::handle) = nullptr;
    };
    NGCORE_API void SetPyArchiveCasters(const std::type_info& ti, const PyArchiveCasters& casters);
    // throws if the type was not registered
    NGCORE_API const PyArchiveCasters& GetPyArchiveCasters(const std::type_info& ti);
    NGCORE_API const PyArchiveCasters* FindPyArchiveCasters(const std::type_info& ti);
  } // namespace detail

  NGCORE_API py::object CastAnyToPy(const std::any& a);
  NGCORE_API std::any CastPyToAny(py::object& obj);

  template<typename T>
  void RegisterPyArchiveCaster()
  {
    detail::PyArchiveCasters c;
    constexpr bool as_shared = has_shared_from_this2<T>::value || !std::is_copy_constructible_v<T>;
    if constexpr (as_shared)
      {
        c.shared_to_py = [](std::shared_ptr<void> p) -> py::object
        {
          if (p.use_count() == 0)   // non-owning, from a raw pointer
            return py::cast(static_cast<T*>(p.get()), py::rv_policy::reference);
          return py::cast(std::static_pointer_cast<T>(p));
        };
        c.py_to_shared = [](py::handle h) -> std::shared_ptr<void> { return py::cast<std::shared_ptr<T>>(h); };
        c.any_to_py = [](const std::any& a) { return py::cast(std::any_cast<std::shared_ptr<T>>(a)); };
        c.py_to_any = [](py::handle h) { return std::any{ py::cast<std::shared_ptr<T>>(h) }; };
        // a std::any holding a shared_ptr<T> reports that type
        detail::SetPyArchiveCasters(typeid(std::shared_ptr<T>), c);
      }
    else
      {
        c.any_to_py = [](const std::any& a) { return py::cast(*std::any_cast<T>(&a)); };
        c.py_to_any = [](py::handle h) { return std::any{ py::cast<T>(h) }; };
      }
    detail::SetPyArchiveCasters(typeid(T), c);
  }

  struct mpi4py_comm {
    mpi4py_comm() = default;
    mpi4py_comm(NG_MPI_Comm value) : value(value) {}
    operator NG_MPI_Comm () { return value; }

    NG_MPI_Comm value;
  };

  // RAII view of a python buffer (replacement for pybind11 py::buffer / buffer_info)
  class PyBufferView
  {
    Py_buffer view{};
    bool valid = false;
  public:
    PyBufferView () = default;
    PyBufferView (const PyBufferView&) = delete;
    PyBufferView (PyBufferView && other) noexcept : view(other.view), valid(other.valid)
    { other.valid = false; }
    PyBufferView & operator= (PyBufferView && other) noexcept
    {
      Release();
      view = other.view; valid = other.valid; other.valid = false;
      return *this;
    }
    ~PyBufferView () { Release(); }

    void Release ()
    {
      if (valid) PyBuffer_Release(&view);
      valid = false;
    }
    // false on failure, python error is cleared
    bool Acquire (py::handle obj, int flags = PyBUF_STRIDES | PyBUF_FORMAT)
    {
      Release();
      if (!PyObject_CheckBuffer(obj.ptr())) return false;
      if (PyObject_GetBuffer(obj.ptr(), &view, flags) != 0)
        {
          PyErr_Clear();
          return false;
        }
      valid = true;
      return true;
    }
    bool Valid () const { return valid; }
    void * Ptr () const { return view.buf; }
    int NDim () const { return view.ndim; }
    Py_ssize_t ItemSize () const { return view.itemsize; }
    Py_ssize_t Shape (int i) const { return view.shape[i]; }
    Py_ssize_t Stride (int i) const { return view.strides ? view.strides[i] : 0; }
    size_t Size () const
    {
      size_t s = 1;
      for (int i = 0; i < view.ndim; i++) s *= size_t(view.shape[i]);
      return s;
    }
    std::string Format () const { return view.format ? view.format : "B"; }
    py::handle Object () const { return view.obj; }
  };

  template <typename T> std::string PyFormat ();
  template <typename T> py::object NumpyDtype ();

  // pybind11 py::array_t<T> replacement: a C-contiguous numpy array of dtype T,
  // the argument is converted with numpy.ascontiguousarray (lists, tuples, other dtypes)
  template <typename T>
  class NumpyArray
  {
    py::object arr;
    PyBufferView view;
  public:
    NumpyArray () = default;
    NumpyArray (NumpyArray &&) = default;
    NumpyArray & operator= (NumpyArray &&) = default;
    NumpyArray (const NumpyArray & other) { if (other.arr.is_valid()) Convert(other.arr); }
    NumpyArray & operator= (const NumpyArray & other) { if (other.arr.is_valid()) Convert(other.arr); return *this; }
    // from any array-like
    explicit NumpyArray (py::handle obj) { Convert(obj); }
    // new zero initialized array of the given shape
    NumpyArray (std::initializer_list<Py_ssize_t> shape)
    {
      py::list sh;
      for (auto s : shape) sh.append(s);
      Convert(py::module_::import_("numpy").attr("zeros")(sh, NumpyDtype<T>()));
    }
    explicit NumpyArray (const std::vector<Py_ssize_t> & shape)
    {
      py::list sh;
      for (auto s : shape) sh.append(s);
      Convert(py::module_::import_("numpy").attr("zeros")(sh, NumpyDtype<T>()));
    }
    explicit NumpyArray (size_t n) : NumpyArray({ Py_ssize_t(n) }) { }
    explicit NumpyArray (Py_ssize_t n) : NumpyArray({ n }) { }
    explicit NumpyArray (int n) : NumpyArray({ Py_ssize_t(n) }) { }
    // copy of n values
    NumpyArray (size_t n, const T * values) : NumpyArray({ Py_ssize_t(n) })
    {
      std::copy(values, values+n, data());
    }
    operator py::object () const { return arr; }
    bool Convert (py::handle obj)
    {
      auto np = py::module_::import_("numpy");
      arr = np.attr("ascontiguousarray")(obj, NumpyDtype<T>());
      if (!view.Acquire(arr, PyBUF_STRIDES | PyBUF_FORMAT | PyBUF_WRITABLE))
        if (!view.Acquire(arr, PyBUF_STRIDES | PyBUF_FORMAT))
          throw Exception("NumpyArray: cannot access array buffer");
      return true;
    }
    py::object Object () const { return arr; }
    bool Valid () const { return arr.is_valid(); }
    int ndim () const { return view.NDim(); }
    size_t size () const { return view.Size(); }
    size_t shape (int i) const { return size_t(view.Shape(i)); }
    size_t itemsize () const { return sizeof(T); }
    size_t nbytes () const { return size() * sizeof(T); }
    T * data () const { return static_cast<T*>(view.Ptr()); }
    T * mutable_data () const { return data(); }
    const T & at (size_t i) const
    {
      if (i >= size()) throw py::index_error("NumpyArray: index out of range");
      return data()[i];
    }
    const T & at (size_t i, size_t j) const
    {
      if (ndim() != 2 || i >= shape(0) || j >= shape(1)) throw py::index_error("NumpyArray: index out of range");
      return (*this)(i, j);
    }
    const T & at (size_t i, size_t j, size_t k) const
    {
      if (ndim() != 3 || i >= shape(0) || j >= shape(1) || k >= shape(2)) throw py::index_error("NumpyArray: index out of range");
      return (*this)(i, j, k);
    }
    T & operator() (size_t i) const { return data()[i]; }
    T & operator() (size_t i, size_t j) const { return data()[i*shape(1) + j]; }
    T & operator() (size_t i, size_t j, size_t k) const { return data()[(i*shape(1) + j)*shape(2) + k]; }
    template <int N> const NumpyArray & unchecked () const { CheckDim(N); return *this; }
    template <int N> NumpyArray & mutable_unchecked () { CheckDim(N); return *this; }
    void CheckDim (int n) const
    {
      if (ndim() != n)
        throw py::value_error(("array has incorrect number of dimensions: " + std::to_string(ndim())
                               + "; expected " + std::to_string(n)).c_str());
    }
  };

  // untyped numpy array (subset of the pybind11 py::array interface)
  class PyArray : public py::object
  {
  public:
    struct DType : public py::object
    {
      DType () = default;
      DType (py::object o) : py::object(std::move(o)) { }
      DType (py::handle h, py::detail::borrow_t) : py::object(h, py::detail::borrow_t()) { }
      DType (py::handle h, py::detail::steal_t) : py::object(h, py::detail::steal_t()) { }
      char kind () const { return py::cast<std::string>(attr("kind"))[0]; }
      size_t itemsize () const { return py::cast<size_t>(attr("itemsize")); }
      py::object Object () const { return *this; }
    };
    PyArray () = default;
    PyArray (py::object o) : py::object(std::move(o)) { }
    PyArray (py::handle h, py::detail::borrow_t) : py::object(h, py::detail::borrow_t()) { }
    PyArray (py::handle h, py::detail::steal_t) : py::object(h, py::detail::steal_t()) { }
    PyArray & operator= (py::object o) { py::object::operator=(std::move(o)); return *this; }
    // numpy.asarray, invalid if the object cannot be converted
    static PyArray ensure (py::handle obj)
    {
      try
        {
          return PyArray(py::module_::import_("numpy").attr("asarray")(obj));
        }
      catch (py::python_error &)
        {
          return PyArray();
        }
    }
    explicit operator bool () const { return is_valid(); }
    py::object Object () const { return *this; }
    DType dtype () const { return DType(py::object(attr("dtype"))); }
    int ndim () const { return py::cast<int>(attr("ndim")); }
    Py_ssize_t shape (int i) const { return py::cast<Py_ssize_t>(attr("shape")[i]); }
    size_t size () const { return py::cast<size_t>(attr("size")); }
    size_t nbytes () const { return py::cast<size_t>(attr("nbytes")); }
    PyArray reshape (std::initializer_list<Py_ssize_t> shape) const
    {
      py::list sh;
      for (auto s : shape) sh.append(s);
      return PyArray(attr("reshape")(sh));
    }
  };

  inline py::bytes BytesFromString (const std::string & s) { return py::bytes(s.data(), s.size()); }

  // "key in container" for any python container
  inline bool PyContains (py::handle container, py::handle key)
  {
    int r = PySequence_Contains(container.ptr(), key.ptr());
    if (r < 0) throw py::python_error();
    return r;
  }

  // struct-module format string of a scalar type
  template <typename T>
  std::string PyFormat ()
  {
    if constexpr (std::is_same_v<T, bool>) return "?";
    else if constexpr (std::is_same_v<T, float>) return "f";
    else if constexpr (std::is_same_v<T, double>) return "d";
    else if constexpr (std::is_same_v<T, std::complex<float>>) return "Zf";
    else if constexpr (std::is_same_v<T, std::complex<double>>) return "Zd";
    else if constexpr (std::is_integral_v<T>)
      {
        constexpr bool s = std::is_signed_v<T>;
        if constexpr (sizeof(T) == 1) return s ? "b" : "B";
        else if constexpr (sizeof(T) == 2) return s ? "h" : "H";
        else if constexpr (sizeof(T) == 4) return s ? "i" : "I";
        else if constexpr (std::is_same_v<T, long> || std::is_same_v<T, unsigned long>) return s ? "l" : "L";
        else return s ? "q" : "Q";
      }
    else
      static_assert(std::is_arithmetic_v<T>, "no buffer format for this type");
  }

  // description of a buffer exported by a C++ object (pybind11 buffer_info replacement)
  struct PyBuffer
  {
    void * ptr = nullptr;
    size_t itemsize = 0;
    std::string format;
    std::vector<Py_ssize_t> shape, strides;
    bool readonly = false;

    PyBuffer () = default;
    template <typename S1, typename S2>
    PyBuffer (const void * aptr, size_t aitemsize, std::string aformat, int ndim,
              std::initializer_list<S1> ashape, std::initializer_list<S2> astrides, bool areadonly = false)
      : ptr(const_cast<void*>(aptr)), itemsize(aitemsize), format(std::move(aformat)), readonly(areadonly)
    {
      for (auto s : ashape) shape.push_back(Py_ssize_t(s));
      for (auto s : astrides) strides.push_back(Py_ssize_t(s));
      if (int(shape.size()) != ndim || strides.size() != shape.size())
        throw Exception("PyBuffer: inconsistent dimensions");
    }
    // contiguous 1d buffer of n scalars
    template <typename T>
    static PyBuffer Of (const T * aptr, size_t n, bool areadonly = false)
    {
      return PyBuffer(aptr, sizeof(T), PyFormat<T>(), 1, { n }, { sizeof(T) }, areadonly);
    }
    size_t NBytes () const
    {
      size_t n = itemsize;
      for (auto s : shape) n *= size_t(s);
      return n;
    }
  };

  // buffer protocol type slots for a bound class T, the getter is set with PyDefBuffer
  template <typename T>
  struct PyBufferSlots
  {
    static inline std::function<PyBuffer(T&)> getter;

    static int GetBuffer (PyObject * self, Py_buffer * view, int flags) noexcept
    {
      view->obj = nullptr;
      PyBuffer * info = nullptr;
      try
        {
          if (!getter)
            throw Exception("no buffer getter registered for this type");
          info = new PyBuffer(getter(*py::cast<T*>(py::handle(self))));
          if ((flags & PyBUF_WRITABLE) == PyBUF_WRITABLE && info->readonly)
            throw Exception("buffer is read-only");
        }
      catch (const std::exception & e)
        {
          delete info;
          PyErr_SetString(PyExc_BufferError, e.what());
          return -1;
        }
      view->internal = info;
      view->obj = self;
      Py_INCREF(self);
      view->buf = info->ptr;
      view->itemsize = Py_ssize_t(info->itemsize);
      view->len = Py_ssize_t(info->NBytes());
      view->readonly = info->readonly ? 1 : 0;
      view->ndim = int(info->shape.size());
      view->format = (flags & PyBUF_FORMAT) ? info->format.data() : nullptr;
      view->shape = info->shape.data();
      view->strides = info->strides.data();
      view->suboffsets = nullptr;
      return 0;
    }
    static void ReleaseBuffer (PyObject *, Py_buffer * view) noexcept
    {
      delete static_cast<PyBuffer*>(view->internal);
    }
    static inline PyType_Slot slots[3] = { { Py_bf_getbuffer, (void*) GetBuffer },
                                           { Py_bf_releasebuffer, (void*) ReleaseBuffer },
                                           { 0, nullptr } };
  };

  // for classes with __init__ constructors (python subclasses with trampolines) and a
  // factory __new__: __init__ is skipped for instances returned by the factory.
  // Use as the last .def(...) of the class
  struct PyMixedConstructors : py::def_visitor<PyMixedConstructors>
  {
    template <typename Class, typename... Extra>
    void execute (Class & cls, const Extra &...)
    {
      py::object init = cls.attr("__init__");
      cls.attr("__init__") = py::cpp_function([init](py::handle self, py::args args, py::kwargs kwargs)
        {
          if (!py::inst_ready(self))
            init(self, *args, **kwargs);
        }, py::is_method(), py::scope(cls), py::name("__init__"));
    }
  };

  // pass as extra argument to py::class_<T>(m, name, PyBufferProtocol<T>())
  template <typename T>
  py::type_slots PyBufferProtocol () { return py::type_slots(PyBufferSlots<T>::slots); }

  template <typename T, typename F>
  void PyDefBuffer (F && f) { PyBufferSlots<T>::getter = std::forward<F>(f); }

  // .def(PyBufferDef([](T & self) { return PyBuffer(...); })) replaces .def_buffer(...)
  template <typename F>
  struct PyBufferDef : py::def_visitor<PyBufferDef<F>>
  {
    F f;
    PyBufferDef (F af) : f(std::move(af)) { }
    template <typename Class, typename... Extra>
    void execute (Class &, const Extra &...)
    {
      PyDefBuffer<typename Class::Type>(f);
    }
  };
  template <typename F> PyBufferDef (F) -> PyBufferDef<F>;

  // numpy dtype objects per C++ type; scalar types come from PyFormat, struct dtypes are
  // registered with RegisterNumpyDtype. Stored as leaked PyObject* (no decref at exit).
  template <typename T>
  PyObject *& NumpyDtypeStorage ()
  {
    static PyObject * dt = nullptr;
    return dt;
  }
  template <typename T>
  void RegisterNumpyDtype (py::object dt)
  {
    Py_XDECREF(NumpyDtypeStorage<T>());
    NumpyDtypeStorage<T>() = dt.inc_ref().ptr();
  }
  // structured dtype from (name, dtype, offset) fields with itemsize sizeof(T)
  template <typename T>
  void RegisterNumpyDtype (std::vector<std::tuple<std::string, py::object, size_t>> fields)
  {
    py::list names, formats, offsets;
    for (auto & [name, fmt, offset] : fields)
      {
        names.append(name);
        formats.append(fmt);
        offsets.append(offset);
      }
    py::dict spec;
    spec["names"] = names;
    spec["formats"] = formats;
    spec["offsets"] = offsets;
    spec["itemsize"] = sizeof(T);
    RegisterNumpyDtype<T>(py::module_::import_("numpy").attr("dtype")(spec));
  }
  template <typename T>
  bool HasNumpyDtype ()
  {
    if (NumpyDtypeStorage<T>()) return true;
    return std::is_arithmetic_v<T> || std::is_same_v<T, std::complex<double>> || std::is_same_v<T, std::complex<float>>;
  }
  template <typename T>
  py::object NumpyDtype ()
  {
    auto & dt = NumpyDtypeStorage<T>();
    if (!dt)
      {
        if constexpr (std::is_same_v<T, std::complex<double>>)
          RegisterNumpyDtype<T>(py::module_::import_("numpy").attr("dtype")("complex128"));
        else if constexpr (std::is_same_v<T, std::complex<float>>)
          RegisterNumpyDtype<T>(py::module_::import_("numpy").attr("dtype")("complex64"));
        else if constexpr (std::is_arithmetic_v<T>)
          RegisterNumpyDtype<T>(py::module_::import_("numpy").attr("dtype")(PyFormat<T>()));
        else
          throw Exception(std::string("no numpy dtype registered for type ") + Demangle(typeid(T).name()));
      }
    return py::borrow(dt);
  }

  // numpy array taking over the memory of a (moved from afterwards) array
  template <typename T>
  py::object MoveToNumpyArray (Array<T> & a)
  {
    auto np = py::module_::import_("numpy");
    if (a.Size() == 0)
      return np.attr("empty")(0, NumpyDtype<T>());
    T * data = a.Data();
    size_t n = a.Size();
    a.NothingToDelete();
    py::capsule owner(data, [](void * p) noexcept { delete [] static_cast<T*>(p); });
    if constexpr (std::is_arithmetic_v<T> && !std::is_same_v<T, bool>)
      {
        return py::ndarray<py::numpy, T, py::ndim<1>>(data, { n }, owner).cast();
      }
    else
      {
        py::object mv = py::steal(PyMemoryView_FromMemory((char*) data, Py_ssize_t(n*sizeof(T)), PyBUF_WRITE));
        if (!mv.is_valid()) throw py::python_error();
        py::object arr = np.attr("frombuffer")(mv, NumpyDtype<T>());
        py::keep_alive_obj(arr, owner);
        return arr;
      }
  }
} // namespace ngcore


////////////////////////////////////////////////////////////////////////////////
// type casters
namespace nanobind {
namespace detail {

  template <> struct type_caster<ngcore::mpi4py_comm>
  {
    NB_TYPE_CASTER(ngcore::mpi4py_comm, const_name("mpi4py_comm"))

    bool from_python (handle src, uint32_t, cleanup_list *) noexcept
    {
      try
        {
          return ngcore::NG_MPI_CommFromMPI4Py(src, value.value);
        }
      catch (...) { return false; }
    }

    static handle from_cpp (ngcore::mpi4py_comm src, rv_policy, cleanup_list *) noexcept
    {
      try
        {
          return ngcore::NG_MPI_CommToMPI4Py(src.value);
        }
      catch (...) { return handle(); }
    }
  };

  template <typename T> struct type_caster<ngcore::NumpyArray<T>>
  {
    NB_TYPE_CASTER(ngcore::NumpyArray<T>, const_name("numpy.ndarray"))

    bool from_python (handle src, uint32_t flags, cleanup_list *) noexcept
    {
      if (src.is_none()) return false;
      if (!(flags & cast_flags::convert) && !PyObject_CheckBuffer(src.ptr())) return false;
      try
        {
          auto np = py::module_::import_("numpy");
          py::object arr = np.attr("asarray")(src);
          py::object dtype = arr.attr("dtype");
          // without conversion only accept arrays with a lossless cast, numpy
          // scalars (0-d) are left to scalar overloads
          if (!(flags & cast_flags::convert)
              && (py::cast<int>(arr.attr("ndim")) == 0
                  || !py::cast<bool>(np.attr("can_cast")(dtype, ngcore::NumpyDtype<T>(), "safe"))))
            return false;
          // never drop an imaginary part
          constexpr bool is_complex = std::is_same_v<T, std::complex<double>> || std::is_same_v<T, std::complex<float>>;
          if (!is_complex && py::cast<std::string>(dtype.attr("kind")) == "c")
            return false;
          return value.Convert(arr);
        }
      catch (...)
        {
          PyErr_Clear();
          return false;
        }
    }
    static handle from_cpp (const ngcore::NumpyArray<T> & src, rv_policy, cleanup_list *) noexcept
    {
      return src.Object().inc_ref();
    }
  };

  template <> struct type_caster<ngcore::PyArray>
  {
    NB_TYPE_CASTER(ngcore::PyArray, const_name("numpy.ndarray"))

    bool from_python (handle src, uint32_t, cleanup_list *) noexcept
    {
      if (src.is_none()) return false;
      value = ngcore::PyArray::ensure(src);
      return bool(value);
    }
    static handle from_cpp (const ngcore::PyArray & src, rv_policy, cleanup_list *) noexcept
    {
      return src.Object().inc_ref();
    }
  };

  template <> struct type_caster<ngcore::PyBufferView>
  {
    NB_TYPE_CASTER(ngcore::PyBufferView, const_name("Buffer"))

    bool from_python (handle src, uint32_t, cleanup_list *) noexcept
    {
      return value.Acquire(src);
    }
    static handle from_cpp (const ngcore::PyBufferView & src, rv_policy, cleanup_list *) noexcept
    {
      return src.Object().inc_ref();
    }
  };

  // automatic conversion of python sequences to Array<T> (and back to lists)
  template <typename Type, typename Entry>
  struct ngcore_list_caster
  {
    using Caster = make_caster<Entry>;
    NB_TYPE_CASTER(Type, const_name("list[") + Caster::Name + const_name("]"))

    bool from_python (handle src, uint32_t flags, cleanup_list * cleanup) noexcept
    {
      size_t size;
      PyObject * temp;
      PyObject ** o = NB_CALL(seq_get)(src.ptr(), &size, &temp);
      value.SetSize0();
      bool success = o != nullptr;
      if (success)
        {
          value.SetAllocSize(size);
          Caster caster;
          flags = flags_for_local_caster<Entry>(flags);
          for (size_t i = 0; i < size; i++)
            {
              if (!caster.from_python(o[i], flags, cleanup) || !caster.template can_cast<Entry>())
                {
                  success = false;
                  break;
                }
              value.Append(caster.operator cast_t<Entry>());
            }
        }
      Py_XDECREF(temp);
      return success;
    }

    template <typename T>
    static handle from_cpp (T && src, rv_policy policy, cleanup_list * cleanup) noexcept
    {
      seq_builder<false> b(src.Size());
      if (NB_UNLIKELY(!b.valid()))
        return {};
      for (auto && v : src)
        {
          handle h = Caster::from_cpp(forward_like_<T>(v), policy, cleanup);
          if (NB_UNLIKELY(!h.is_valid()))
            return {};
          b.put(h);
        }
      return b.commit();
    }
  };

  // only arrays with the default index type, like the pybind11 version
  template <typename T>
  struct type_caster<ngcore::Array<T>, enable_if_t<!ngcore::IsPyBufferElement<T>::value>>
    : ngcore_list_caster<ngcore::Array<T>, T> { };

} // namespace detail
} // namespace nanobind
////////////////////////////////////////////////////////////////////////////////

namespace ngcore
{
  NGCORE_API extern bool ngcore_have_numpy;
  NGCORE_API extern bool parallel_pickling;

  // Python class name type traits
  template <typename T>
  struct PyNameTraits {
    static const std::string & GetName()
    {
      static const std::string name = typeid(T).name();
      return name;
    }
  };

  template <typename T>
  std::string GetPyName(const char *prefix = 0) {
    std::string s;
    if(prefix) s = std::string(prefix);
    s+= PyNameTraits<T>::GetName();
    return s;
  }

  template<>
  struct PyNameTraits<int> {
    static std::string GetName() { return "I"; }
  };

  template<>
  struct PyNameTraits<unsigned> {
    static std::string GetName() { return "U"; }
  };

  template<>
  struct PyNameTraits<float> {
    static std::string GetName() { return "F"; }
  };

  template<>
  struct PyNameTraits<double> {
    static std::string GetName() { return "D"; }
  };

  template<>
  struct PyNameTraits<size_t> {
    static std::string GetName() { return "S"; }
  };

  template<typename T>
  struct PyNameTraits<std::shared_ptr<T>> {
    static std::string GetName()
    { return std::string("sp_")+GetPyName<T>(); }
  };

  inline std::string BytesToString (py::handle h)
  {
    auto b = py::borrow<py::bytes>(h);
    return std::string(b.c_str(), b.size());
  }

  template<typename ARCHIVE>
  class NGCORE_API_EXPORT PyArchive : public ARCHIVE
  {
  private:
    py::list lst;
    size_t index = 0;
    std::map<std::string, VersionInfo> version_needed;
  protected:
    using ARCHIVE::stream;
    using ARCHIVE::version_map;
  public:
    PyArchive(const py::object& alst = py::none()) :
      ARCHIVE(std::make_shared<std::stringstream>()),
      lst(alst.is_none() ? py::list() : py::borrow<py::list>(alst))
    {
      ARCHIVE::shallow_to_python = true;
      if(Input())
        {
          size_t n = lst.size();
          stream = std::make_shared<std::stringstream>(BytesToString(lst[n-1]));
          *this & version_needed;
          for(auto& libversion : version_needed)
            if(libversion.second > GetLibraryVersion(libversion.first))
              throw Exception("Error in unpickling data:\nLibrary " + libversion.first +
                              " must be at least " + libversion.second.to_string());
          stream = std::make_shared<std::stringstream>(BytesToString(lst[n-2]));
          version_map.clear();  // libraries missing in the archive count as oldest version
          *this & version_map;
          stream = std::make_shared<std::stringstream>(BytesToString(lst[n-3]));
        }
    }

    void NeedsVersion(const std::string& library, const std::string& version) override
    {
      if(Output())
        {
          version_needed[library] = version_needed[library] > version ? version_needed[library] : version;
        }
    }

    using ARCHIVE::Output;
    using ARCHIVE::Input;
    using ARCHIVE::FlushBuffer;
    using ARCHIVE::operator&;
    using ARCHIVE::operator<<;
    using ARCHIVE::GetVersion;
    void ShallowOutPtr(std::shared_ptr<void> p, const std::type_info& ti) override
    { lst.append(detail::GetPyArchiveCasters(ti).shared_to_py(std::move(p))); }
    void ShallowInPtr(std::shared_ptr<void>& p, const std::type_info& ti) override
    {
      py::object obj = lst[index++];
      if (obj.is_none()) p = nullptr;
      else p = detail::GetPyArchiveCasters(ti).py_to_shared(obj);
    }
    void ShallowOutAny(const std::any& a) override { lst.append(CastAnyToPy(a)); }
    void ShallowInAny(std::any& a) override
    {
      py::object obj = lst[index++];
      a = CastPyToAny(obj);
    }

    py::list WriteOut()
    {
      auto version_runtime = GetLibraryVersions();
      FlushBuffer();
      auto bytes = [this] ()
      {
        auto s = std::static_pointer_cast<std::stringstream>(stream)->str();
        return py::bytes(s.data(), s.size());
      };
      lst.append(bytes());
      stream = std::make_shared<std::stringstream>();
      *this & version_runtime;
      FlushBuffer();
      lst.append(bytes());
      stream = std::make_shared<std::stringstream>();
      *this & version_needed;
      FlushBuffer();
      lst.append(bytes());
      return lst;
    }
  };

  ////////////////////////////////////////////////////////////////////////////
  // pickling
  //
  // Objects that are default constructible (and don't use shared_from_this) are
  // unpickled in place into the python instance: __getstate__ / __setstate__,
  // the same protocol as the pybind11 version used, so old pickles stay readable.
  // Other objects are created by a static __ngs_unpickle__ and pickle through
  // __reduce__ as (pyngcore._unpickle, (cls, state)).

  namespace detail
  {
    template <typename T> struct IsSharedPtrType : std::false_type { };
    template <typename T> struct IsSharedPtrType<std::shared_ptr<T>> : std::true_type { };

    template <typename T>
    constexpr bool pickle_in_place = std::is_default_constructible_v<T> && !has_shared_from_this2<T>::value;

    // construct / assign the value of a python instance
    template <typename T, typename F>
    void ConstructInPlace (py::handle self, F && construct)
    {
      T * p = py::inst_ptr<T>(self);
      bool ready = py::inst_ready(self);
      if (ready)
        p->~T();
      try
        {
          construct(p);
        }
      catch (...)
        {
          if (ready)
            py::inst_set_state(self, false, false);
          throw;
        }
      if (!ready)
        py::inst_mark_ready(self);
    }

    template <typename Class, typename F>
    void DefReducePickle (Class & cl, F && unpickle)
    {
      cl.def("__reduce__", [](py::handle self)
      {
        py::object state = self.attr("__getstate__")();
        // a python function: nanobind functions cannot be pickled by reference
        return py::make_tuple(py::module_::import_("pyngcore").attr("_unpickle"),
                              py::make_tuple(self.type(), state));
      });
      cl.def_static("__ngs_unpickle__", std::forward<F>(unpickle));
    }

    template <typename T>
    auto OwnUnpickled (T * val)
    {
      return std::shared_ptr<T>(val);
    }
  }

  template<typename T, typename T_ARCHIVE_OUT=BinaryOutArchive, typename T_ARCHIVE_IN=BinaryInArchive>
  struct NGSPickle : py::def_visitor<NGSPickle<T, T_ARCHIVE_OUT, T_ARCHIVE_IN>>
  {
    template <typename Class, typename... Extra>
    void execute (Class & cl, const Extra &... extra)
    {
      cl.def("__getstate__", [](T * self)
      {
        PyArchive<T_ARCHIVE_OUT> ar;
        ar.SetParallel(parallel_pickling);
        ar & self;
        return py::make_tuple(ar.WriteOut());
      }, extra...);
      if constexpr (detail::pickle_in_place<T>)
        cl.def("__setstate__", [](py::handle self, py::tuple state)
        {
          PyArchive<T_ARCHIVE_IN> ar(state[0]);
          detail::ConstructInPlace<T>(self, [&ar](T * p) { ar.UnarchiveInPlace(p); });
        });
      else
        detail::DefReducePickle(cl, [](py::tuple state)
        {
          T * val = nullptr;
          PyArchive<T_ARCHIVE_IN> ar(state[0]);
          ar & val;
          return detail::OwnUnpickled(val);
        });
    }
  };

  // py::pickle replacement: getter(self) -> state, setter(state) -> T (unpickled in place)
  // or -> shared_ptr<T> / T* (new object, pickled through __reduce__)
  template <typename Getter, typename Setter>
  struct PyPickle : py::def_visitor<PyPickle<Getter, Setter>>
  {
    Getter getter;
    Setter setter;
    PyPickle (Getter g, Setter s) : getter(std::move(g)), setter(std::move(s)) { }

    template <typename Class, typename... Extra>
    void execute (Class & cl, const Extra &... extra)
    {
      using T = typename Class::Type;
      using R = std::decay_t<decltype(std::declval<Setter>()(std::declval<py::tuple>()))>;
      cl.def("__getstate__", getter, extra...);
      if constexpr (std::is_pointer_v<R> || detail::IsSharedPtrType<R>::value)
        detail::DefReducePickle(cl, setter);
      else
        {
          static_assert(std::is_same_v<R, T>, "pickle setter must return the class type or a (shared) pointer to it");
          cl.def("__setstate__", [setter = setter](py::handle self, py::tuple state)
          {
            R res = setter(state);
            detail::ConstructInPlace<T>(self, [&res](T * p) { new (p) T(std::move(res)); });
          });
        }
    }
  };
  template <typename Getter, typename Setter>
  PyPickle (Getter, Setter) -> PyPickle<Getter, Setter>;


  // pybind11-style override lookup for trampoline classes (NB_TRAMPOLINE member nb_trampoline):
  //   if (auto overload = PyGetOverride(nb_trampoline, "name")) return py::cast<T>(overload(args...));
  struct PyOverride
  {
    std::optional<py::detail::ticket> ticket;
    py::handle self;
    PyOverride (const py::detail::trampoline & t, const char * name)
      : self(t.base())
    {
      // names that are not bound at all (pybind11 returned no override)
      static std::set<std::pair<PyTypeObject*, std::string>> missing;
      auto key = std::make_pair(Py_TYPE(self.ptr()), std::string(name));
      if (missing.count(key)) return;
      try
        {
          ticket.emplace(t, name, py::detail::str_hash(name), false);
        }
      catch (const std::exception &)
        {
          missing.insert(key);
        }
    }
    explicit operator bool () const { return ticket && ticket->key.is_valid(); }
    template <typename... Args>
    py::object operator() (Args &&... args) const
    {
      return self.attr(ticket->key)(std::forward<Args>(args)...);
    }
  };
  inline PyOverride PyGetOverride (const py::detail::trampoline & t, const char * name)
  {
    return PyOverride(t, name);
  }

  // constructor for classes living in shared_ptr: the instance is created with
  // make_shared, so shared_from_this works from the start
  template <typename T, typename... Args>
  auto InitShared ()
  {
    return py::new_([](Args... args) { return std::make_shared<T>(std::forward<Args>(args)...); });
  }

  // factory style constructor for value classes that also have factory constructors
  // (nanobind does not allow mixing __init__ and __new__ constructors in one class)
  template <typename T, typename... Args>
  auto InitValue ()
  {
    return py::new_([](Args... args) { return T(std::forward<Args>(args)...); });
  }

  // dict from keyword style arguments: PyDictKw(py::arg("a") = 1, py::arg("b") = "x")
  template <typename... Args>
  py::dict PyDictKw (const Args &... args)
  {
    py::dict d;
    ((d[args.name_] = args.value), ...);
    return d;
  }

  template<typename T>
  Array<T> makeCArray(const py::object& obj)
  {
    Array<T> arr;
    if(py::isinstance<py::list>(obj))
        for(auto val : py::borrow<py::list>(obj))
          arr.Append(py::cast<T>(val));
    else if(py::isinstance<py::tuple>(obj))
      for(auto val : py::borrow<py::tuple>(obj))
        arr.Append(py::cast<T>(val));
    else
      throw py::type_error("Cannot convert Python object to C Array");
    return arr;
  }

  template <typename T>
  py::object makePyTuple (const BaseArrayObject<T> & ar)
  {
    py::tuple_builder res(ar.Size());
    for (auto i : Range(ar))
      res.put(ar[i]);
    return res.commit();
  }

  template <typename T, typename TIND=typename FlatArray<T>::index_type>
  void ExportArray (py::module_ &m)
  {
      using TFlat = FlatArray<T, TIND>;
      using TArray = Array<T, TIND>;
      bool has_buffer = ngcore_have_numpy && HasNumpyDtype<T>();
      std::string suffix = GetPyName<T>() + "_" +
        GetPyName<TIND>();
      std::string fname = std::string("FlatArray_") + suffix;
      auto flatarray_class = has_buffer ? py::class_<TFlat>(m, fname.c_str(), PyBufferProtocol<TFlat>())
                                        : py::class_<TFlat>(m, fname.c_str());
      flatarray_class
        .def ("__len__", [] ( TFlat &self ) { return self.Size(); } )
        .def ("__getitem__",
              [](TFlat & self, TIND i) -> T&
                             {
                               auto reli = i - IndexBASE<TIND>();
                               if (reli < 0 || reli >= self.Size())
                                 throw py::index_error();
                               return self[i];
                             },
              py::rv_policy::reference_internal)
        .def ("__setitem__",
              [](TFlat & self, TIND i, T val) -> T&
                             {
                               auto reli = i - IndexBASE<TIND>();
                               if (reli < 0 || reli >= self.Size())
                                 throw py::index_error();
                               self[i] = val;
                               return self[i];
                             },
              py::rv_policy::reference_internal)

        .def ("__setitem__",
              [](TFlat & self, py::slice slice, T val)
              {
                auto [start, step, slicelength] = InitSlice (slice, self.Size());
                // python slices are 0-based
                for (size_t i = 0; i < slicelength; i++, start+=step)
                  self[IndexBASE<TIND>()+start] = val;
              })

        .def("__iter__", [] ( TFlat & self) {
             return py::make_iterator<py::rv_policy::reference_internal> (py::type<TFlat>(), "iterator", self.begin(), self.end());
             }, py::keep_alive<0,1>()) // keep array alive while iterator is used

        .def("__str__", [](TFlat& self)
                        {
                          return ToString(self);
                        })
      ;

      if (has_buffer)
        {
          PyDefBuffer<TFlat>([](TFlat & self)
          {
            std::string format = "B";
            if constexpr (std::is_arithmetic_v<T> || std::is_same_v<T, std::complex<double>> || std::is_same_v<T, std::complex<float>>)
              format = PyFormat<T>();
            return PyBuffer(self.Addr(0), sizeof(T), format, 1,
                            { self.Size() }, { sizeof(T) * (self.Addr(1) - self.Addr(0)) });
          });
          flatarray_class.def("NumPy", [](py::object self)
          {
            return py::module_::import_("numpy").attr("frombuffer")(self, NumpyDtype<T>());
          });
        }

      std::string aname = std::string("Array_") + suffix;
      auto arr = py::class_<TArray, TFlat> (m, aname.c_str())
        .def("__init__", [] (TArray * self, size_t n) { new (self) TArray(n); }, py::arg("n"), "Makes array of given length")
        .def("__init__", [] (TArray * self, const std::vector<T> & x)
                  {
                    size_t s = x.size();
                    new (self) TArray(s);
                    for (auto i : Range(*self))
                      (*self)[i] = x[i-IndexBASE<TIND>()];
                  }, py::arg("vec"), "Makes array with given list of elements")
        ;
      if constexpr(is_archivable<TArray>)
        arr.def(NGSPickle<TArray>());
      py::implicitly_convertible<std::vector<T>, TArray>();
    }

  template <typename T>
  void ExportTable (py::module_ &m)
  {
    py::class_<ngcore::Table<T>> (m, ("Table_"+GetPyName<T>()).c_str())
      .def("__init__", [] (Table<T> * self, py::list blocks)
                    {
                       size_t size = blocks.size();
                       Array<int> cnt(size);
                       size_t i = 0;
                       for (auto block : blocks)
                         cnt[i++] = py::len(block);

                       i = 0;
                       new (self) Table<T>(cnt);
                       for (auto block : blocks)
                         {
                           auto row = (*self)[i++];
                           size_t j = 0;
                           for (auto val : block)
                             row[j++] = py::cast<T>(val);
                         }
                    }, py::arg("blocks"), "a list of lists")

      .def ("__len__", [] (Table<T> &self ) { return self.Size(); } )
      .def ("__getitem__",
            [](Table<T> & self, size_t i) -> FlatArray<T>
            {
              if (i >= self.Size())
                throw py::index_error();
              return self[i];
            }, py::keep_alive<0,1>())
      .def("__str__", [](Table<T> & self)
           {
             return ToString(self);
           })
      ;
  }


  void NGCORE_API SetFlag(Flags &flags, std::string s, py::object value);
  // Parse python kwargs to flags
  Flags NGCORE_API CreateFlagsFromKwArgs(const py::kwargs& kwargs, py::object pyclass = py::none(),
                                         py::list info = py::list());
  // Create python dict from kwargs
  py::dict NGCORE_API CreateDictFromFlags(const Flags& flags);


} // namespace ngcore

#endif // NETGEN_CORE_PYTHON_NGCORE_HPP
