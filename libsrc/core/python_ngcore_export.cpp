#include "archive.hpp"
#include "python_ngcore.hpp"
#include "bitarray.hpp"
#include "taskmanager.hpp"
#include "mpi_wrapper.hpp"
#include "memtracer.hpp"

using namespace ngcore;
using namespace std;

// Truth value of a scalar, the bool caster rejects numpy.bool_ and int.
// Containers (no __bool__) go to the next overload.
static bool ScalarToBool (py::handle v)
{
  if (!PyType_GetSlot(Py_TYPE(v.ptr()), Py_nb_bool))
    throw py::next_overload();
  return bool(py::bool_(v));
}

NB_MODULE(pyngcore, m) // NOLINT
{
  NanobindModuleInit();
  try
    {
      auto numpy = py::module_::import_("numpy");
      ngcore_have_numpy = !numpy.is_none();
    }
  catch(...) {}

  // unpickling of objects created by a static __ngs_unpickle__ (see DefReducePickle)
  m.def("_unpickle", [](py::type_object cls, py::tuple state)
  {
    return cls.attr("__ngs_unpickle__")(state);
  }, py::arg("cls"), py::arg("state"));

  ExportArray<int>(m);
  ExportArray<unsigned>(m);
  ExportArray<size_t>(m);
  ExportArray<double>(m);
  ExportArray<float>(m);
  ExportArray<signed short>(m);
  ExportArray<signed char>(m);
  ExportArray<unsigned short>(m);
  ExportArray<unsigned char>(m);

  // Compiler dependent implementation of size_t
  if constexpr(!is_same_v<size_t, uint64_t>)
    ExportArray<uint64_t>(m);

  ExportTable<int>(m);

  py::class_<NG_MPI_Comm>(m, "_NG_MPI_Comm")
          ;
  m.def("InitMPI", &InitMPI, py::arg("mpi_library_path")=py::none());
  m.def("MPI_Loaded", &MPI_Loaded);

  py::class_<BitArray>(m, "BitArray")
    .def(py::new_([] (size_t n) { return make_shared<BitArray>(n); }),py::arg("n"))
    .def(py::new_([] (const BitArray& a) { return make_shared<BitArray>(a); } ), py::arg("ba"))
    .def(py::new_([] (py::sequence a)
                  {
                    if (py::isinstance<py::str>(a) || py::isinstance<py::bytes>(a))
                      throw py::type_error("BitArray needs a sequence of bools");
                    auto ba = make_shared<BitArray>(py::len(a));
                    ba->Clear();
                    // truth value of any object, a bool caster rejects numpy.bool_ and int
                    for (size_t i = 0; i < ba->Size(); i++)
                      if (py::bool_(py::object(a[i]))) ba->SetBit(i);
                    return ba;
                  } ), py::arg("vec"))
    .def(NGSPickle<BitArray>())
    .def("__str__", &ToString<BitArray>)
    .def("__len__", &BitArray::Size)
    .def("__getitem__", [] (BitArray & self, int i)
                                         {
                                           if (i < 0) i+=self.Size();
                                           if (i < 0 || i >= self.Size())
                                             throw py::index_error();
                                           return self.Test(i);
                                         }, py::arg("pos"), "Returns bit from given position")
    .def("__setitem__", [] (BitArray & self, int i, py::object value)
                                         {
                                           bool b = ScalarToBool(value);
                                           if (i < 0) i+=self.Size();
                                           if (i < 0 || i >= self.Size())
                                             throw py::index_error();
                                           if (b) self.SetBit(i); else self.Clear(i);
                                         }, py::arg("pos"), py::arg("value"), "Clear/Set bit at given position")

    .def("__setitem__", [] (BitArray & self, py::slice inds, py::object value)
                                         {
                                           bool b = ScalarToBool(value);
                                           auto [start, step, n] = InitSlice (inds, self.Size());

                                           if (start == 0 && n == self.Size() && step == 1)
                                             { // base branch
                                               if (b)
                                                 self.Set();
                                               else
                                                 self.Clear();
                                             }
                                           else
                                             {
                                               if (b)
                                                 for (size_t i=0; i<n; i++, start+=step)
                                                   self.SetBit(start);
                                               else
                                                 for (size_t i=0; i<n; i++, start+=step)
                                                   self.Clear(start);
                                             }
                                         }, py::arg("inds"), py::arg("value"), "Clear/Set bit at given positions")

    .def("__setitem__", [] (BitArray & self, py::slice inds, BitArray & ba)
                                         {
                                           auto [start, step, n] = InitSlice (inds, self.Size());
                                           if (ba.Size() != n)
                                             throw py::value_error("BitArray slice assignment: sizes don't match");

                                           if (start == 0 && n == self.Size() && step == 1)
                                             {
                                               self = ba;
                                             }
                                           else
                                             {
                                               for (size_t i = 0; i < n; i++, start += step)
                                                 {
                                                   bool b = ba.Test(i);
                                                   if (b)
                                                     self.SetBit(start);
                                                   else
                                                     self.Clear(start);
                                                 }
                                             }
                                         }, py::arg("inds"), py::arg("ba"), "copy BitArray")

    .def("__setitem__", [](BitArray & self,  IntRange range, py::object value)
      {
        bool b = ScalarToBool(value);
        if (range.First() > range.Next() || range.Next() > self.Size())
          throw py::index_error("BitArray: range out of bounds");
        if (b)
          for (size_t i : range)
            self.SetBit(i);
        else
          for (size_t i : range)
            self.Clear(i);
      }, py::arg("range"), py::arg("value"), "Set value for range of indices" )

    .def("NumSet", &BitArray::NumSet)
    .def("Set", [] (BitArray & self) { self.Set(); }, "Set all bits")
    .def("Set", [] (BitArray & self, size_t i)
                                   {
                                       if (i >= self.Size()) throw py::index_error();
                                       self.SetBit(i);
                                   }, py::arg("i"), "Set bit at given position")
    .def("Clear", [] (BitArray & self) { self.Clear(); }, "Clear all bits")
    .def("Clear", [] (BitArray & self, size_t i)
                                   {
                                       if (i >= self.Size()) throw py::index_error();
                                       self.Clear(i);
                                   }, py::arg("i"), "Clear bit at given position")


    .def(py::self | py::self)
    .def(py::self & py::self)
    #ifdef __clang__
    #pragma GCC diagnostic push
    #pragma GCC diagnostic ignored "-Wself-assign-overloaded"
    #endif
    .def(py::self |= py::self)
    .def(py::self &= py::self)
    #ifdef __clang__
    #pragma GCC diagnostic pop
    #endif
    .def(~py::self)
    ;

  py::class_<Flags>(m, "Flags")
    .def(py::init<>())
    .def("__str__", &ToString<Flags>)
    .def("__init__", [](Flags * self, py::dict kwargs) {
          new (self) Flags();
          for (auto d : kwargs)
            SetFlag(*self, py::cast<string>(d.first), py::borrow(d.second));
    }, "Create flags from dict")
    .def("__init__", [](Flags * self, py::kwargs kwargs) {
          new (self) Flags();
          for (auto d : kwargs)
            SetFlag(*self, py::cast<string>(d.first), py::borrow(d.second));
        }, "Create flags from kwargs")
    // .def(NGSPickle<Flags>()) // in future versions we can kick out backward compatibility
    .def(PyPickle([](Flags &f)
        {
          PyArchive<BinaryOutArchive> ar;
          ar.SetParallel(parallel_pickling);
          ar & f;
          auto output = py::make_tuple(ar.WriteOut());
          return output;
        },
        [](py::tuple state)
        {
          if(py::isinstance<py::list>(state[0]))
            {
              Flags flags;
              PyArchive<BinaryInArchive> ar(state[0]);
              ar & flags;
              return flags;
            }
          else
            {
              // flags have been pickled with old Netgen version
              string s = py::cast<string>(state[0]);
              std::stringstream str(s);
              Flags flags;
              flags.LoadFlags(str);
              return flags;
            }
        }
    ))
    .def("Set",[](Flags & self,const py::dict & aflags)->Flags&
    {
      SetFlag(self, "", aflags);
      return self;
    }, py::arg("aflag"), "Set the flags by given dict", py::rv_policy::reference)

    .def("Set",[](Flags & self, const char * akey, const py::object & value)->Flags&
    {
        SetFlag(self, akey, value);
        return self;
    }, py::arg("akey"), py::arg("value"), "Set flag by given value.", py::rv_policy::reference)

    .def("keys", [](Flags & self) -> py::object {
        return CreateDictFromFlags(self).attr("keys")();
    })
    .def("__getitem__", [](Flags & self, const string& name) -> py::object {

          if(self.NumListFlagDefined(name))
            return py::cast(self.GetNumListFlag(name));

          if(self.StringListFlagDefined(name))
            return py::cast(self.GetStringListFlag(name));

          if(self.NumFlagDefined(name))
            return py::cast(*self.GetNumFlagPtr(name));

          if(self.StringFlagDefined(name))
            return py::cast(self.GetStringFlag(name));

          if(self.FlagsFlagDefined(name))
            return py::cast(self.GetFlagsFlag(name));

          if(self.AnyFlagDefined(name))
            return CastAnyToPy(self.GetAnyFlag(name));

          return py::cast(self.GetDefineFlag(name));
      }, py::arg("name"), "Return flag by given name")
    .def("ToDict", [](const Flags& flags)
    {
      return CreateDictFromFlags(flags);
    })
    .def("items", [](const Flags& flags) -> py::object
    {
      return CreateDictFromFlags(flags).attr("items")();
    })
  ;
  py::implicitly_convertible<py::dict, Flags>();

  py::class_<xbool>(m, "xbool")
    .def(py::init<>())
    .def(py::init<bool>(), py::arg("b"))
    .def("__str__", &ToString<xbool>)
    .def_prop_ro("is_true", &xbool::IsTrue)
    .def_prop_ro("is_false", &xbool::IsFalse)
    .def_prop_ro("is_maybe", &xbool::IsMaybe)
    ;


  py::enum_<level::level_enum>(m, "LOG_LEVEL", py::is_arithmetic(), "Logging level")
    .value("Trace", level::trace)
    .value("Debug", level::debug)
    .value("Info", level::info)
    .value("Warn", level::warn)
    .value("Error", level::err)
    .value("Critical", level::critical)
    .value("Off", level::off);

  m.def("SetLoggingLevel", &SetLoggingLevel, py::arg("level"), py::arg("logger")="",
        "Set logging level, if name is given only to the specific logger, else set the global logging level");
  m.def("AddFileSink", &AddFileSink, py::arg("filename"), py::arg("level"), py::arg("logger")="",
        "Add File sink, either only to logger specified or globally to all loggers");
  m.def("AddConsoleSink", &AddConsoleSink, py::arg("level"), py::arg("logger")="",
        "Add console output for specific logger or all if none given");
  m.def("ClearLoggingSinks", &ClearLoggingSinks, py::arg("logger")="",
        "Clear sinks of specific logger, or all if none given");
  m.def("FlushOnLoggingLevel", &FlushOnLoggingLevel, py::arg("level"), py::arg("logger")="",
        "Flush every message with level at least `level` for specific logger or all loggers if none given.");

  m.def("RunWithTaskManager",
          [](py::object lam)
                           {
                             GetLogger("TaskManager")->info("running Python function with task-manager");
                             RunWithTaskManager ([&] () { lam(); });
                           }, py::arg("lam"), R"raw_string(
Parameters:

lam : object
  input function

)raw_string")
          ;

  m.def("SetNumThreads", &TaskManager::SetNumThreads, py::arg("threads"), R"raw_string(
Set number of threads

Parameters:

threads : int
  input number of threads

)raw_string");

  m.def("GetNumThreads", &TaskManager::GetNumThreads,
        "Number of threads of the active TaskManager (1 if none is active)");

  // local TaskManager class to be used as context manager in Python
  class ParallelContextManager {
      int num_threads;
    public:
      ParallelContextManager() : num_threads(0) {
        TaskManager::SetPajeTrace(0);
        PajeTrace::SetMaxTracefileSize(0);
      };
      ParallelContextManager(size_t pajesize) : num_threads(0) {
        TaskManager::SetPajeTrace(pajesize > 0);
        PajeTrace::SetMaxTracefileSize(pajesize);
      }
      void Enter() {num_threads = EnterTaskManager(); }
      void Exit(py::object exc_type, py::object exc_value, py::object traceback) {
          ExitTaskManager(num_threads);
          num_threads = 0;
      }
    };

  py::class_<ParallelContextManager>(m, "TaskManager")
    .def(py::init<>())
    .def(py::init<size_t>(), "pajetrace"_a, "Run paje-tracer, specify buffersize in bytes")
    .def("__enter__", &ParallelContextManager::Enter)
    .def("__exit__", &ParallelContextManager::Exit)
    .def("__timing__", &TaskManager::Timing)
    ;


  py::class_<SuspendTaskManager>(m, "SuspendTaskManager")
        .def(py::init<int>(),py::arg("sleep_usecs")=1000,
             "sleep_usecs : int\n    number of microseconds the worker threads sleep")
        .def("__enter__", [](SuspendTaskManager &self) -> SuspendTaskManager& {
            return self;
        }, py::rv_policy::reference)
        .def("__exit__", [](SuspendTaskManager &self, py::object exc_type, py::object exc_value, py::object traceback) {
            return false;
        });

  py::class_<PajeTrace>(m, "PajeTrace")
    .def(py::new_( [] (string filename, size_t size_mb, bool threads, bool thread_counter, bool memory)
          {
              PajeTrace::SetMaxTracefileSize(size_mb*1024*1024);
              PajeTrace::SetTraceThreads(threads);
              PajeTrace::SetTraceMemory(memory);
              PajeTrace::SetTraceThreadCounter(thread_counter);
              trace = new PajeTrace(TaskManager::GetMaxThreads(), filename);
              return trace;
          }), py::arg("filename")="ng.trace", py::arg("size")=1000,
              py::arg("threads")=true, py::arg("thread_counter")=false,
              py::arg("memory")=true,
              "size in Megabytes"
        )
    .def("__enter__", [](PajeTrace & self) { })
    .def("__exit__", [](PajeTrace & self, py::args) { trace = nullptr; memtrace = nullptr; })
    .def_static("SetTraceThreads", &PajeTrace::SetTraceThreads)
    .def_static("SetTraceThreadCounter", &PajeTrace::SetTraceThreadCounter)
    .def_static("SetMaxTracefileSize", &PajeTrace::SetMaxTracefileSize)
    .def_static("SetTraceMemory", &PajeTrace::SetTraceMemory)
    .def_static("SetMemoryTraceThreshold", &PajeTrace::SetMemoryTraceThreshold, py::arg("bytes"),
                "host allocations below this size (bytes) are not traced, default 4096")
    ;

    m.def("GetRSSMemory", GetRSSMemory);
    m.def("PrintMemoryUsage", [](std::filesystem::path log_file, std::string msg, int n_frames) {
        auto inspect = py::module_::import_("inspect");
        auto frame = inspect.attr("currentframe")();
        while(n_frames-- > 0 && !frame.attr("f_back").is_none())
            frame = frame.attr("f_back");
        string filename = py::cast<string>(frame.attr("f_code").attr("co_filename"));
        auto line = py::cast<int>(frame.attr("f_lineno"));
        if(log_file != "")
        {
            ofstream out(log_file, std::ios::app);
            PrintMemoryUsage(filename.c_str(), line, msg, out);
        }
        else
            PrintMemoryUsage(filename.c_str(), line, msg);
    }, py::arg("log_file") = "", py::arg("msg") = "", py::arg("n_frames") = 0,
        "Parameters:\n\nlog_file : str\n    If given, memory usage information is appended to this file, otherwise printed to stdout\nmsg : str\n    Additional message to be printed together with memory usage information\nn_frames : int\n    Number of stack frames to go back to get the filename and line number for the log message, set it to 1 if you have a wrapper function that calls this function");

    py::class_<Timer<>>(m, "Timer")
    .def(py::init<const string&>())
    .def("Start", static_cast<void (Timer<>::*)()const>(&Timer<>::Start), "start timer")
    .def("Stop", static_cast<void (Timer<>::*)()const>(&Timer<>::Stop), "stop timer")
    .def_prop_ro("time", &Timer<>::GetTime, "returns time")
    .def("__enter__", static_cast<void (Timer<>::*)()const>(&Timer<>::Start))
    .def("__exit__", [](Timer<>& t, py::object, py::object, py::object)
                     {
                       t.Stop();
                     })
    ;

  m.def("Timers",
          []()
           {
             py::list timers;
             for (int i = 0; i < NgProfiler::SIZE; i++)
               if (!NgProfiler::timers[i].name.empty())
               {
                 py::dict timer;
                 timer["name"] = py::str(NgProfiler::timers[i].name.c_str());
                 timer["time"] = py::float_(NgProfiler::GetTime(i));
                 timer["counts"] = py::int_(NgProfiler::GetCounts(i));
                 timer["flops"] = py::float_(NgProfiler::GetFlops(i));
                 timer["Gflop/s"] = py::float_(NgProfiler::GetFlops(i)/NgProfiler::GetTime(i)*1e-9);
                 timers.append(timer);
               }
             return timers;
           }, "Returns list of timers"
           );
  m.def("ResetTimers", &NgProfiler::Reset);

  py::class_<NgMPI_Comm>(m, "MPI_Comm")
    .def(py::init<>(), "serial communicator (rank 0 of 1)")
    .def("__init__", [] (NgMPI_Comm * self, mpi4py_comm comm) { new (self) NgMPI_Comm(comm); })
    .def("WTime", [](NgMPI_Comm  & c) { return NG_MPI_Wtime(); })
    .def_prop_ro ("mpi4py", [](NgMPI_Comm & self) { return py::borrow(NG_MPI_CommToMPI4Py(self)); })
    .def_prop_ro ("rank", &NgMPI_Comm::Rank)
    .def_prop_ro ("size", &NgMPI_Comm::Size)
    .def("Barrier", &NgMPI_Comm::Barrier)
    .def("Sum", [](NgMPI_Comm  & c, double x) { return c.AllReduce(x, NG_MPI_SUM); })
    .def("Min", [](NgMPI_Comm  & c, double x) { return c.AllReduce(x, NG_MPI_MIN); })
    .def("Max", [](NgMPI_Comm  & c, double x) { return c.AllReduce(x, NG_MPI_MAX); })
    .def("Sum", [](NgMPI_Comm  & c, int x) { return c.AllReduce(x, NG_MPI_SUM); })
    .def("Min", [](NgMPI_Comm  & c, int x) { return c.AllReduce(x, NG_MPI_MIN); })
    .def("Max", [](NgMPI_Comm  & c, int x) { return c.AllReduce(x, NG_MPI_MAX); })
    .def("Sum", [](NgMPI_Comm  & c, size_t x) { return c.AllReduce(x, NG_MPI_SUM); })
    .def("Min", [](NgMPI_Comm  & c, size_t x) { return c.AllReduce(x, NG_MPI_MIN); })
    .def("Max", [](NgMPI_Comm  & c, size_t x) { return c.AllReduce(x, NG_MPI_MAX); })
    .def("SubComm", [](NgMPI_Comm & c, std::vector<int> proc_list) {
        Array<int> procs(proc_list.size());
        for (int i = 0; i < procs.Size(); i++)
          { procs[i] = proc_list[i]; }
        if (!procs.Contains(c.Rank()))
          { throw Exception("rank "+ToString(c.Rank())+" not in subcomm"); }
        return c.SubCommunicator(procs);
      }, py::arg("procs"));
  ;

  m.def("_GetArchiveRegisteredClasses", []() {
      const auto & reg = GetTypeRegister();
      py::dict class_dict;
      for (const auto & [name, info] : reg)
      {
        class_dict[py::str(name.c_str())] = py::make_tuple(
            (uintptr_t)info.creator,
            (uintptr_t)info.upcaster,
            (uintptr_t)info.downcaster,
            (uintptr_t)info.cargs_archiver
        );
      }
      return class_dict;
  });


  py::implicitly_convertible<mpi4py_comm, NgMPI_Comm>();
}
