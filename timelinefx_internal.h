#ifndef TIMELINEFX_INTERNAL_H
#define TIMELINEFX_INTERNAL_H

#include "timelinefx.h"

#define tfxAPI_EDITOR

//Override this if you'd prefer a different way to allocate the pools for sub allocation in host memory.
#ifndef tfxALLOCATE_POOL
#define tfxALLOCATE_POOL malloc
#endif

#ifndef tfxMAX_MEMORY_POOLS
#define tfxMAX_MEMORY_POOLS 32
#endif

#ifndef tfxMAX_THREADS
#define tfxMAX_THREADS 64
#endif

#ifndef tfxMAX_FORCES
#define tfxMAX_FORCES 8
#endif

//Kept out of tfx_force_type itself so a sentinel does not have to be answered by every switch over the type
#define tfxFORCE_TYPE_COUNT 5

//Extra particles per second spacing can add at most, for new emitters and GPU emitters that had no limit
#define tfxDEFAULT_SPAWN_DISTANCE_MAX_RATE 200.f

//---------------------------------------
/*  Zest_Pocket_Allocator, a Two Level Segregated Fit memory allocator
	This is my own memory allocator from https://github.com/peterigz/zloc
	This is used in TimelineFX to manage memory allocation. A large pool is created and allocated from. New pools are created if it runs out of space
	(and you initialised TimelineFX to do so).
*/
//---------------------------------------
#include <assert.h>
#include <stdlib.h>
#include <limits.h>
#include <stddef.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdbool.h>
#include <inttypes.h>
#include <stdint.h>
#include <string.h>
#include <ctype.h>
#include <errno.h>

#if defined(_WIN32)
// <Windows.h> is deliberately NOT included here â€” it leaks a large macro
// surface (min/max, near/far, GDI names, ...) into every consumer TU. The few
// OS primitives the library needs are isolated in timelinefx.cpp; this header
// only needs <process.h> (_beginthreadex) and <intrin.h> (atomic intrinsics),
// neither of which pollutes the macro namespace. The OS mutex/condition
// objects are held as opaque storage in tfx_sync_t below.
#include <process.h>
#include <intrin.h>
#else
#include <pthread.h>
#endif

// Calling convention for functions handed to the OS thread-creation call
// (__stdcall on Windows). __stdcall is a compiler keyword, so this does not
// depend on <Windows.h>'s WINAPI macro.
#if defined(_WIN32)
#define TFX_THREAD_CALL __stdcall
#else
#define TFX_THREAD_CALL
#endif

#define tfx__Min(a, b) (((a) < (b)) ? (a) : (b))
#define tfx__Max(a, b) (((a) > (b)) ? (a) : (b))
#define tfx__Clamp(min, max, v) (v < min) ? min : (v > max) ? max : v

typedef int tfx_index;
typedef unsigned int tfx_sl_bitmap;
typedef unsigned int tfx_uint;
typedef unsigned int tfx_thread_access;
typedef unsigned char tfx_byte;
typedef int tfx_bool;
typedef void *tfx_pool;

#if !defined (TFX_ASSERT)
#if defined(NDEBUG)
//Unlike assert, this keeps the condition in the release build as an unevaluated operand so that
//variables only used inside asserts do not become unused-variable warnings.
#define TFX_ASSERT(condition) ((void)sizeof((condition) ? 1 : 0))
#else
//Prints through the print callback first, so a host logging through it sees which assert stopped the program
#define TFX_ASSERT(condition) ((condition) ? (void)0 : (tfx_Print("TimelineFX assert failed: %s (%s:%d)", #condition, __FILE__, __LINE__), assert(false)))
#endif
#endif

//Stale ids (the effect expired and its slot moved on) are expected so only malformed ids assert
#define TFX_VALIDATE_EFFECT(pm, effect_id, return_value) do { \
if (!tfx__valid_effect_id(pm, effect_id)) { \
	TFX_ASSERT(tfx__effect_id_in_range(pm, effect_id) && "Invalid effect id passed to TimelineFX API function"); \
	return return_value; \
} \
} while (0)

#define tfxGLOBAL_FORCE_SLOT_BITS 8
#define tfxGLOBAL_FORCE_SLOT_MASK ((1u << tfxGLOBAL_FORCE_SLOT_BITS) - 1u)
#define tfxGLOBAL_FORCE_GEN_MASK ((1u << (32 - tfxGLOBAL_FORCE_SLOT_BITS)) - 1u)

//Stale global force ids (removed or cleared) are silent no-ops; malformed ids assert in debug
#define TFX_VALIDATE_GLOBAL_FORCE(stage, force_id, return_value) do { \
if (!tfx__valid_global_force_id(stage, force_id)) { \
	TFX_ASSERT(tfx__global_force_id_in_range(force_id) && "Invalid global force id passed to TimelineFX API function"); \
	return return_value; \
} \
} while (0)

#define TFX_VALIDATE_ANIMATION(animation_manager, animation_id, return_value) do { \
if (!tfx__valid_animation_id(animation_manager, animation_id)) { \
	TFX_ASSERT(0 && "Invalid animation id passed to TimelineFX API function"); \
	return return_value; \
} \
} while (0)

#define TFX_DEPRECATED assert(0 && "Function is deprecated");

#define TFX_ASSERT_INIT(magic) TFX_ASSERT(magic == tfxSTRUCT_IDENTIFIER)
#define TFX_ASSERT_HANDLE(handle) TFX_ASSERT(handle && (*((int*)handle) & 0xFFFF) == tfxSTRUCT_IDENTIFIER)
#define TFX_VALID_IDENTIFIER(handle) (handle && (*((int*)handle) & 0xFFFF) == tfxSTRUCT_IDENTIFIER)
#define TFX_STRUCT_TYPE(handle) (tfx_struct_type)(*((int*)handle) & 0xFFFF0000)
#define TFX_VALID_HANDLE(handle, struct_type) (TFX_VALID_IDENTIFIER(handle) && TFX_STRUCT_TYPE(handle) == struct_type)

#define tfx__is_pow2(x) ((x) && !((x) & ((x) - 1)))
#define tfx__glue2(x, y) x ## y
#define tfx__glue(x, y) tfx__glue2(x, y)
#define tfx__static_assert(exp) \
    typedef char tfx__glue(static_assert, __LINE__) [(exp) ? 1 : -1]

#if (defined(_MSC_VER) && defined(_M_X64)) || defined(__x86_64__)
#define tfx__64BIT
typedef size_t tfx_size;
typedef size_t tfx_fl_bitmap;
typedef int tfxLONG;
#define TFX_ONE 1ULL
#else
typedef size_t tfx_size;
typedef size_t tfx_fl_bitmap;
typedef int tfxLONG;
#define TFX_ONE 1U
#endif

#ifndef MEMORY_ALIGNMENT_LOG2
#if defined(tfx__64BIT)
#define MEMORY_ALIGNMENT_LOG2 3        //64 bit
#else
#define MEMORY_ALIGNMENT_LOG2 2        //32 bit
#endif
#endif

#define tfxPrint(message, ...) tfx_Print(message, ##__VA_ARGS__)
#define TFX_PRINT_ERROR(message, ...) tfx_Print("TimelineFX error: " message, ##__VA_ARGS__)

#define tfx__KILOBYTE(Value) ((Value) * 1024LL)
#define tfx__MEGABYTE(Value) (tfx__KILOBYTE(Value) * 1024LL)

#ifndef TFX_MAX_SIZE_INDEX
#if defined(tfx__64BIT)
#define TFX_MAX_SIZE_INDEX 32
#else
#define TFX_MAX_SIZE_INDEX 30
#endif
#endif

tfx__static_assert(TFX_MAX_SIZE_INDEX < 64);

typedef struct tfx_sync_s {
#ifdef _WIN32
	// Opaque storage for a Win32 CRITICAL_SECTION + two CONDITION_VARIABLEs, so
	// this header does not need <Windows.h>. void* arrays give natural pointer
	// alignment (which both types require). The exact sizes are pinned by
	// static_assert against the real Win32 types in timelinefx.cpp; the OS calls
	// that reinterpret this storage also live there.
#if defined(tfx__64BIT)
	void *mutex[5];              // sizeof(CRITICAL_SECTION) == 40 on x64
#else
	void *mutex[6];              // sizeof(CRITICAL_SECTION) == 24 on x86
#endif
	void *empty_condition[1];    // sizeof(CONDITION_VARIABLE) == sizeof(void*)
	void *full_condition[1];
#else
	pthread_mutex_t mutex;
	pthread_cond_t empty_condition;
	pthread_cond_t full_condition;
#endif
} tfx_sync_t;

#ifdef __cplusplus
extern "C" {
#endif

// Synchronization primitive operations. Implemented in timelinefx.cpp so the
// OS threading APIs (Win32 CRITICAL_SECTION/CONDITION_VARIABLE or pthreads)
// stay out of this header.
void tfx__sync_init(tfx_sync_t *sync);
void tfx__sync_cleanup(tfx_sync_t *sync);
void tfx__sync_lock(tfx_sync_t *sync);
void tfx__sync_unlock(tfx_sync_t *sync);
void tfx__sync_wait_empty(tfx_sync_t *sync);
void tfx__sync_wait_full(tfx_sync_t *sync);
void tfx__sync_signal_empty(tfx_sync_t *sync);
void tfx__sync_signal_full(tfx_sync_t *sync);
//Wake ALL waiters on empty_condition, not just one. Needed where several threads can be
//blocked on the same predicate and every one of them has to re-test it - waking a single
//waiter would leave the others blocked forever even though the predicate is now false.
void tfx__sync_broadcast_empty(tfx_sync_t *sync);

//Portable thread identifier helpers. Used to allow re-entrant calls from a
//thread that already owns a long-running operation (e.g. sprite data recording)
//while making external threads wait until that operation finishes.
#ifdef _WIN32
typedef unsigned long tfx_thread_id_t;
#else
typedef pthread_t tfx_thread_id_t;
#endif
// GetCurrentThreadId / Sleep (Win32) and pthread_self / nanosleep both pull in
// OS headers, so these are implemented in timelinefx.cpp. The comparison has no
// OS dependency and stays inline.
tfx_thread_id_t tfx__current_thread_id(void);
void tfx__thread_sleep_ms(int ms);
tfxINTERNAL inline bool tfx__thread_id_equal(tfx_thread_id_t a, tfx_thread_id_t b) {
#ifdef _WIN32
	return a == b;
#else
	return pthread_equal(a, b) != 0;
#endif
}

#define tfx__MAXIMUM_BLOCK_SIZE (TFX_ONE << TFX_MAX_SIZE_INDEX)

enum tfx__constants {
	tfx__MEMORY_ALIGNMENT = 1 << MEMORY_ALIGNMENT_LOG2,
	tfx__SECOND_LEVEL_INDEX_LOG2 = 5,
	tfx__FIRST_LEVEL_INDEX_COUNT = TFX_MAX_SIZE_INDEX,
	tfx__SECOND_LEVEL_INDEX_COUNT = 1 << tfx__SECOND_LEVEL_INDEX_LOG2,
	#ifdef TFX_SAFEGUARDS
	tfx__BLOCK_POINTER_OFFSET = sizeof(void*) * 2 + sizeof(tfx_size),
	tfx__BLOCK_SIZE_OVERHEAD = sizeof(tfx_size) + sizeof(void*),
	#else
	tfx__BLOCK_POINTER_OFFSET = sizeof(void*) + sizeof(tfx_size),
	tfx__BLOCK_SIZE_OVERHEAD = sizeof(tfx_size),
	#endif
	tfx__MINIMUM_BLOCK_SIZE = 16,
	tfx__POINTER_SIZE = sizeof(void*),
	tfx__SMALLEST_CATEGORY = (1 << (tfx__SECOND_LEVEL_INDEX_LOG2 + MEMORY_ALIGNMENT_LOG2))
};

typedef enum tfx__boundary_tag_flags {
	tfx__BLOCK_IS_FREE = 1 << 0,
	tfx__PREV_BLOCK_IS_FREE = 1 << 1,
} tfx__boundary_tag_flags;

typedef enum tfx__error_codes {
	tfx__OK,
	tfx__INVALID_FIRST_BLOCK,
	tfx__INVALID_BLOCK_FOUND,
	tfx__PHYSICAL_BLOCK_MISALIGNMENT,
	tfx__INVALID_SEGRATED_LIST,
	tfx__WRONG_BLOCK_SIZE_FOUND_IN_SEGRATED_LIST,
	tfx__SECOND_LEVEL_BITMAPS_NOT_INITIALISED
} tfx__error_codes;

typedef enum tfx__thread_ops {
	tfx__FREEING_BLOCK = 1 << 0,
	tfx__ALLOCATING_BLOCK = 1 << 1
} tfx__thread_ops;

/*
	Each block has a header that if used only has a pointer to the previous physical block
	and the size. If the block is free then the prev and next free blocks are also stored.
*/
typedef struct tfx_header {
	struct tfx_header *prev_physical_block;
	/*	Note that the size is either 4 or 8 bytes aligned so the boundary tag (2 flags denoting
		whether this or the previous block is free) can be stored in the first 2 least
		significant bits	*/
	tfx_size size;
	#ifdef TFX_SAFEGUARDS
	struct tfx_allocator *allocator;
	#endif
	/*
	User allocation will start here when the block is used. When the block is free prev and next
	are pointers in a linked list of free blocks within the same class size of blocks
	*/
	struct tfx_header *prev_free_block;
	struct tfx_header *next_free_block;
} tfx_header;

typedef struct tfx_allocation_stats_t {
	tfx_size capacity;
	tfx_size free;
	int blocks_in_use;
	int free_blocks;
} tfx_allocation_stats_t;

typedef struct tfx_allocator {
	/*	This is basically a terminator block that free blocks can point to if they're at the end
		of a free list. */
	tfx_header null_block;
	#if defined(TFX_THREAD_SAFE)
	/* Multithreading protection*/
	volatile tfx_thread_access access;
	#endif
	void *remote_user_data;
	tfx_size(*get_block_size_callback)(const tfx_header* block);
	void(*merge_next_callback)(void *remote_user_data, tfx_header* block, tfx_header *next_block);
	void(*merge_prev_callback)(void *remote_user_data, tfx_header* prev_block, tfx_header *block);
	void(*split_block_callback)(void *remote_user_data, tfx_header* block, tfx_header* trimmed_block, tfx_size remote_size);
	void(*add_pool_callback)(void *remote_user_data, void* block_extension);
	void(*unable_to_reallocate_callback)(void *remote_user_data, tfx_header *block, tfx_header *new_block);
	tfx_size block_extension_size;
	void *user_data;
	tfx_size minimum_allocation_size;
	tfx_size allocated_size;
	/*	Here we store all of the free block data. first_level_bitmap is either a 32bit int
	or 64bit depending on whether tfx__64BIT is set. Second_level_bitmaps are an array of 32bit
	ints. segregated_lists is a two level array pointing to free blocks or null_block if the list
	is empty. */
	tfx_fl_bitmap first_level_bitmap;
	tfx_sl_bitmap second_level_bitmaps[tfx__FIRST_LEVEL_INDEX_COUNT];
	tfx_header *segregated_lists[tfx__FIRST_LEVEL_INDEX_COUNT][tfx__SECOND_LEVEL_INDEX_COUNT];
	tfx_allocation_stats_t stats;
} tfx_allocator;

/*
A minimal remote header block. You can define your own header to store additional information but it must include
"tfx_size" size and memory_offset in the first 2 fields.
*/
typedef struct tfx_remote_header {
	tfx_size size;
	tfx_size memory_offset;
} tfx_remote_header;

typedef struct tfx_pool_stats_t {
	int used_blocks;
	int free_blocks;
	tfx_size free_size;
	tfx_size used_size;
} tfx_pool_stats_t;

#define tfx__map_size (remote_size ? remote_size : size)
#define tfx__do_size_class_callback(block) allocator->get_block_size_callback(block)
#define tfx__do_merge_next_callback allocator->merge_next_callback(allocator->remote_user_data, block, next_block)
#define tfx__do_merge_prev_callback allocator->merge_prev_callback(allocator->remote_user_data, prev_block, block)
#define tfx__do_split_block_callback allocator->split_block_callback(allocator->remote_user_data, block, trimmed, remote_size)
#define tfx__do_add_pool_callback allocator->add_pool_callback(allocator->remote_user_data, block)
#define tfx__do_unable_to_reallocate_callback tfx_header *new_block = tfx__block_from_allocation(allocation); tfx_header *block = tfx__block_from_allocation(ptr); allocator->unable_to_reallocate_callback(allocator->remote_user_data, block, new_block)
#define tfx__block_extension_size (allocator->block_extension_size & ~1)
#define tfx__call_maybe_split_block tfx__maybe_split_block(allocator, block, size, remote_size)

#if defined (_MSC_VER) && (_MSC_VER >= 1400) && (defined (_M_IX86) || defined (_M_X64))
/* Microsoft Visual C++ support on x86/X64 architectures. */

#include <intrin.h>

static inline int tfx__scan_reverse(tfx_size bitmap) {
	unsigned long index;
	#if defined(tfx__64BIT)
	return _BitScanReverse64(&index, bitmap) ? index : -1;
	#else
	return _BitScanReverse(&index, bitmap) ? index : -1;
	#endif
}

static inline unsigned int tfx__count_bits(unsigned int number) {
	return __popcnt(number);
}

static inline unsigned int tfx__count_bits64(tfxU64 number) {
	#if defined(tfx__64BIT)
	return (unsigned int)__popcnt64(number);
	#else
	return __popcnt((unsigned int)number) + __popcnt((unsigned int)(number >> 32));
	#endif
}

static inline int tfx__scan_forward(tfx_size bitmap)
{
	unsigned long index;
	#if defined(tfx__64BIT)
	return _BitScanForward64(&index, bitmap) ? index : -1;
	#else
	return _BitScanForward(&index, bitmap) ? index : -1;
	#endif
}

#ifdef _WIN32
static inline tfx_thread_access tfx__compare_and_exchange(volatile tfx_thread_access* target, tfx_thread_access value, tfx_thread_access original) {
	return _InterlockedCompareExchange((volatile long *)target, value, original);
}

//x86 stores are already release ordered, so only the compiler needs fencing
static inline void tfx__store_release(volatile tfx_thread_access *target, tfx_thread_access value) {
	_ReadWriteBarrier();
	*target = value;
}

//x86 loads are already acquire ordered, so only the compiler needs fencing
static inline tfx_thread_access tfx__load_acquire(volatile tfx_thread_access *source) {
	tfx_thread_access value = *source;
	_ReadWriteBarrier();
	return value;
}

//For values another thread may write while they're read, ordered by an acquire or release elsewhere
#define tfx__load_relaxed(source) (*(source))
#define tfx__store_relaxed(target, value) (*(target) = (value))
#endif

#define tfx__writebarrier _WriteBarrier();
#define tfx__readbarrier _ReadBarrier();
#define tfx__strcpy(dst, size, src) strcpy_s(dst, size, src)
#define tfx__fseek _fseeki64
#define tfx__ftell _ftelli64
#define TFX_ALIGN_AFFIX(v)
#define TFX_PACKED_STRUCT

#elif defined(__GNUC__) && ((__GNUC__ > 4) || (__GNUC__ == 4 && __GNUC_MINOR__ >= 8)) && \
(defined(__i386__) || defined(__x86_64__)) || defined(__clang__)
/* GNU C/C++ or Clang support on x86/x64 architectures. */

static inline int tfx__scan_reverse(tfx_size bitmap)
{
	if (bitmap == 0) return -1;
	#if defined(tfx__64BIT)
	return 64 - __builtin_clzll(bitmap) - 1;
	#else
	return 32 - __builtin_clz((int)bitmap) - 1;
	#endif
}

static inline unsigned int tfx__count_bits(unsigned int number) {
	return __builtin_popcount(number);
}

static inline unsigned int tfx__count_bits64(tfxU64 number) {
	return (unsigned int)__builtin_popcountll(number);
}

static inline int tfx__scan_forward(tfx_size bitmap)
{
	#if defined(tfx__64BIT)
	return __builtin_ffsll(bitmap) - 1;
	#else
	return __builtin_ffs((int)bitmap) - 1;
	#endif
}

static inline tfx_thread_access tfx__compare_and_exchange(volatile tfx_thread_access* target, tfx_thread_access value, tfx_thread_access original) {
	return __sync_val_compare_and_swap(target, original, value);
}

static inline void tfx__store_release(volatile tfx_thread_access *target, tfx_thread_access value) {
	__atomic_store_n(target, value, __ATOMIC_RELEASE);
}

static inline tfx_thread_access tfx__load_acquire(volatile tfx_thread_access *source) {
	return __atomic_load_n(source, __ATOMIC_ACQUIRE);
}

//For values another thread may write while they're read, ordered by an acquire or release elsewhere
#define tfx__load_relaxed(source) __atomic_load_n(source, __ATOMIC_RELAXED)
#define tfx__store_relaxed(target, value) __atomic_store_n(target, value, __ATOMIC_RELAXED)

#define tfx__writebarrier __asm__ __volatile__ ("" : : : "memory");
#define tfx__readbarrier __asm__ __volatile__ ("" : : : "memory");
#define tfx__strcpy(dst, size, src) strcpy(dst, src)
#define tfx__fseek fseeko
#define tfx__ftell ftello
#define TFX_ALIGN_AFFIX(v)            __attribute__((aligned(v)))
#define TFX_PACKED_STRUCT            __attribute__((packed))

#else

static inline unsigned int tfx__count_bits(unsigned int n) {
	unsigned int count = 0;
	while (n > 0) {
		n &= (n - 1);
		count++;
	}
	return count;
}

static inline unsigned int tfx__count_bits64(tfxU64 n) {
	unsigned int count = 0;
	while (n > 0) {
		n &= (n - 1);
		count++;
	}
	return count;
}

#endif

tfxAPI tfx_allocator *tfx_InitialiseAllocator(void *memory);
tfxAPI tfx_allocator *tfx_InitialiseAllocatorWithPool(void *memory, tfx_size size);
tfxAPI tfx_pool *tfx_AddPool(tfx_allocator *allocator, void *memory, tfx_size size);
tfxAPI tfx_size tfx_AllocatorSize(void);
tfxAPI tfx_pool *tfx_GetPool(tfx_allocator *allocator);
tfxAPI void *tfx_Allocate(tfx_allocator *allocator, tfx_size size);
tfxAPI void *tfx_Reallocate(tfx_allocator *allocator, void *ptr, tfx_size size);
tfxAPI void *tfx_AllocateAligned(tfx_allocator *allocator, tfx_size size, tfx_size alignment);
tfxAPI int tfx_Free(tfx_allocator *allocator, void *allocation);
tfxAPI void* tfx_PromoteLinearBlock(tfx_allocator *allocator, void* linear_alloc_mem, tfx_size used_size);
tfxAPI tfx_bool tfx_RemovePool(tfx_allocator *allocator, tfx_pool *pool);
tfxAPI void tfx_SetMinimumAllocationSize(tfx_allocator *allocator, tfx_size size);
tfxAPI tfx_pool_stats_t tfx_CreateMemorySnapshot(const tfx_pool *pool);
tfxAPI void tfx_VerifyPool(tfx_allocator *allocator, const tfx_pool *pool);

//Remote memory
tfxAPI tfx_allocator *tfx_InitialiseAllocatorForRemote(void *memory);
tfxAPI void tfx_SetBlockExtensionSize(tfx_allocator *allocator, tfx_size size);
tfxAPI int tfx_FreeRemote(tfx_allocator *allocator, void *allocation);
tfxAPI void *tfx_AllocateRemote(tfx_allocator *allocator, tfx_size remote_size);
tfxAPI tfx_size tfx_CalculateRemoteBlockPoolSize(tfx_allocator *allocator, tfx_size remote_pool_size);
tfxAPI void tfx_AddRemotePool(tfx_allocator *allocator, void *block_memory, tfx_size block_memory_size, tfx_size remote_pool_size);
tfxAPI void* tfx_BlockUserExtensionPtr(const tfx_header *block);
tfxAPI void* tfx_AllocationFromExtensionPtr(const void *block);

//Linear allocator
typedef struct tfx_linear_allocator_t {
	void *data;
	tfx_size buffer_size;
	tfx_size current_offset;
	void *user_data;
	struct tfx_linear_allocator_t *next;
} tfx_linear_allocator_t;
tfxAPI int tfx_InitialiseLinearAllocator(tfx_linear_allocator_t *allocator, void *memory, tfx_size size);
tfxAPI void tfx_ResetLinearAllocator(tfx_linear_allocator_t *allocator);
tfxAPI void *tfx_LinearAllocation(tfx_linear_allocator_t *allocator, tfx_size size_requested);
tfxAPI tfx_size tfx_GetMarker(tfx_linear_allocator_t *allocator);
tfxAPI void tfx_ResetToMarker(tfx_linear_allocator_t *allocator, tfx_size marker);
tfxAPI void tfx_SetLinearAllocatorUserData(tfx_linear_allocator_t *allocator, void *user_data);
tfxAPI void tfx_AddNextLinearAllocator(tfx_linear_allocator_t *allocator, tfx_linear_allocator_t *next);
tfxAPI tfx_size tfx_GetLinearAllocatorCapacity(tfx_linear_allocator_t *allocator);
tfxAPI int tfx_SafeCopy(void *dst, void *src, tfx_size size);
tfxAPI int tfx_SafeCopyBlock(void *dst_block_start, void *dst, const void *src, tfx_size size);
tfxAPI int tfx_SafeMemset(void *allocation, void *dst, int value, tfx_size size);

//--End of user functions

//Private inline functions, user doesn't need to call these

static inline void tfx__map(tfx_size size, tfx_index *fli, tfx_index *sli) {
	*fli = tfx__scan_reverse(size);
	if (*fli <= tfx__SECOND_LEVEL_INDEX_LOG2) {
		*fli = 0;
		*sli = (int)size / (tfx__SMALLEST_CATEGORY / tfx__SECOND_LEVEL_INDEX_COUNT);
		return;
	}
	size = size & ~(TFX_ONE << *fli);
	*sli = (tfx_index)(size >> (*fli - tfx__SECOND_LEVEL_INDEX_LOG2)) % tfx__SECOND_LEVEL_INDEX_COUNT;
}

static inline void tfx__null_merge_callback(void *remote_user_data, tfx_header *block1, tfx_header *block2) { return; }
void tfx__remote_merge_next_callback(void *remote_user_data, tfx_header *block1, tfx_header *block2);
void tfx__remote_merge_prev_callback(void *remote_user_data, tfx_header *block1, tfx_header *block2);
tfx_size tfx__get_remote_size(const tfx_header *block);
static inline void tfx__null_split_callback(void *remote_user_data, tfx_header *block, tfx_header *trimmed, tfx_size remote_size) { return; }
static inline void tfx__null_add_pool_callback(void *remote_user_data, void *block) { return; }
static inline void tfx__null_unable_to_reallocate_callback(void *remote_user_data, tfx_header *block, tfx_header *new_block) { return; }

static inline tfx_index tfx__find_next_size_up(tfx_fl_bitmap map, tfx_uint start) {
	//Mask out all bits up to the start point of the scan
	map &= (~0ULL << (start + 1));
	return tfx__scan_forward(map);
}

static inline tfx_bool tfx__is_free_block(const tfx_header *block) {
	return block->size & tfx__BLOCK_IS_FREE;   
	//If you're crashing here, then you're probably trying to free
	//something that isn't a memory block. Maybe you should be
	//zest_vec_free or zest_map_free or maybe freeing someting twice?
}

//Debug tool to make sure that if a first level bitmap has a bit set, then the corresponding second level index should contain a value
//It also walks every free list verifying bidirectional link integrity, free flags, and size-class membership.
//The most common cause of asserts here is where memory has been written to the wrong address. Check for buffers where they where resized
//but the buffer pointer that was being written too was not updated after the resize for example.
//For complementary coverage of the physical block chain (boundary tags, merge invariants, intact prev/next links),
//see tfx_VerifyPool.
static inline void tfx__verify_lists(tfx_allocator *allocator) {
	tfx_header *null_block = &allocator->null_block;
	for (int fli = 0; fli != tfx__FIRST_LEVEL_INDEX_COUNT; ++fli) {
		tfx_bool fl_set = (allocator->first_level_bitmap & (TFX_ONE << fli)) != 0;
		if (fl_set) {
			//bit in first level is set but according to the second level bitmap array there are no blocks so the first level
			//bitmap bit should have been 0
			TFX_ASSERT(allocator->second_level_bitmaps[fli] > 0);
		} else {
			//Conversely if the first level bit is clear, no second level bits should be set in this row
			TFX_ASSERT(allocator->second_level_bitmaps[fli] == 0);
		}
		for (int sli = 0; sli != tfx__SECOND_LEVEL_INDEX_COUNT; ++sli) {
			tfx_bool sl_set = (allocator->second_level_bitmaps[fli] & (1U << sli)) != 0;
			tfx_header *head = allocator->segregated_lists[fli][sli];
			if (!sl_set) {
				//Bit clear so the segregated list head must point at null_block
				TFX_ASSERT(head == null_block);
				continue;
			}
			//Bit set so the head must hold a real free block
			TFX_ASSERT(head != null_block);
			//Walk the list, verifying each link
			tfx_header *prev = null_block;
			tfx_header *block = head;
			int safety = 0;
			while (block != null_block) {
				//Block must be marked free
				TFX_ASSERT(tfx__is_free_block(block));
				//Block's size must map back to the list (fli, sli) it lives in
				tfx_index block_fli, block_sli;
				tfx__map(tfx__do_size_class_callback(block), &block_fli, &block_sli);
				TFX_ASSERT(block_fli == fli && block_sli == sli);
				//Bidirectional link integrity. The previous link of the head is null_block; for
				//every other node, prev->next must point back to the current block.
				TFX_ASSERT(block->prev_free_block == prev);
				if (prev != null_block) {
					TFX_ASSERT(prev->next_free_block == block);
				}
				prev = block;
				block = block->next_free_block;
				//Cycle / runaway list detection
				TFX_ASSERT(++safety < 1000000);
			}
		}
	}
}

//Read only functions
static inline tfx_bool tfx__has_free_block(const tfx_allocator *allocator, tfx_index fli, tfx_index sli) {
	return allocator->first_level_bitmap & (TFX_ONE << fli) && allocator->second_level_bitmaps[fli] & (1U << sli);
}

static inline tfx_bool tfx__is_used_block(const tfx_header *block) {
	return !(block->size & tfx__BLOCK_IS_FREE);
}

static inline tfx_bool tfx__prev_is_free_block(const tfx_header *block) {
	return block->size & tfx__PREV_BLOCK_IS_FREE;
}

static inline void* tfx__align_ptr(const void* ptr, tfx_size align) {
	uintptr_t aligned = (((uintptr_t)ptr) + (align - 1)) & ~(align - 1);
	TFX_ASSERT(0 == (align & (align - 1)) && "must align to a power of two");
	return (void*)aligned;
}

static inline tfx_bool tfx__is_aligned(tfx_size size, tfx_size alignment) {
	return (size % alignment) == 0;
}

static inline tfx_bool tfx__ptr_is_aligned(void *ptr, tfx_size alignment) {
	uintptr_t address = (uintptr_t)ptr;
	return (address % alignment) == 0;
}

static inline tfx_size tfx__align_size_down(tfx_size size, tfx_size alignment) {
	return size - (size % alignment);
}

static inline tfx_size tfx__align_size_up(tfx_size size, tfx_size alignment) {
	tfx_size remainder = size % alignment;
	if (remainder != 0) {
		size += alignment - remainder;
	}
	return size;
}

static inline tfx_size tfx__adjust_size(tfx_size size, tfx_size minimum_size, tfx_size alignment) {
	return tfx__Min(tfx__Max(tfx__align_size_up(size, alignment), minimum_size), tfx__MAXIMUM_BLOCK_SIZE);
}

static inline tfx_size tfx__block_size(const tfx_header *block) {
	return block->size & ~(tfx__BLOCK_IS_FREE | tfx__PREV_BLOCK_IS_FREE);
}

static inline tfx_header *tfx__block_from_allocation(const void *allocation) {
	return (tfx_header*)((char*)allocation - tfx__BLOCK_POINTER_OFFSET);
}

static inline tfx_header *tfx__null_block(tfx_allocator *allocator) {
	return &allocator->null_block;
}

static inline void* tfx__block_user_ptr(const tfx_header *block) {
	return (char*)block + tfx__BLOCK_POINTER_OFFSET;
}

static inline tfx_header* tfx__first_block_in_pool(const tfx_pool *pool) {
	return (tfx_header*)((char*)pool - tfx__POINTER_SIZE);
}

static inline tfx_header *tfx__next_physical_block(const tfx_header *block) {
	return (tfx_header*)((char*)tfx__block_user_ptr(block) + tfx__block_size(block));
}

static inline tfx_bool tfx__next_block_is_free(const tfx_header *block) {
	return tfx__is_free_block(tfx__next_physical_block(block));
}

static inline tfx_header *tfx__allocator_first_block(tfx_allocator *allocator) {
	return (tfx_header*)((char*)allocator + tfx_AllocatorSize() - tfx__POINTER_SIZE);
}

static inline tfx_bool tfx__is_last_block_in_pool(const tfx_header *block) {
	return tfx__block_size(block) == 0;
}

//Write functions
#if defined(TFX_THREAD_SAFE)

#define tfx__lock_thread_access(allocator)												\
do { \
} while (0 != tfx__compare_and_exchange(&allocator->access, 1, 0)); \
TFX_ASSERT(allocator->access != 0);

#define tfx__unlock_thread_access(allocator) tfx__store_release(&allocator->access, 0);

#else

#define tfx__lock_thread_access(allocator)
#define tfx__unlock_thread_access(allocator)

#endif
void *tfx__allocate(tfx_allocator *allocator, tfx_size size, tfx_size remote_size);

static inline void tfx__set_block_size(tfx_header *block, tfx_size size) {
	tfx_size boundary_tag = block->size & (tfx__BLOCK_IS_FREE | tfx__PREV_BLOCK_IS_FREE);
	block->size = size | boundary_tag;
}

static inline void tfx__set_prev_physical_block(tfx_header *block, tfx_header *prev_block) {
	block->prev_physical_block = prev_block;
}

static inline void tfx__zero_block(tfx_header *block) {
	block->prev_physical_block = 0;
	block->size = 0;
}

static inline void tfx__mark_block_as_used(tfx_header *block) {
	block->size &= ~tfx__BLOCK_IS_FREE;
	tfx_header *next_block = tfx__next_physical_block(block);
	next_block->size &= ~tfx__PREV_BLOCK_IS_FREE;
}

static inline void tfx__mark_block_as_free(tfx_header *block) {
	block->size |= tfx__BLOCK_IS_FREE;
	tfx_header *next_block = tfx__next_physical_block(block);
	next_block->size |= tfx__PREV_BLOCK_IS_FREE;
}

static inline void tfx__block_set_used(tfx_header *block) {
	block->size &= ~tfx__BLOCK_IS_FREE;
}

static inline void tfx__block_set_free(tfx_header *block) {
	block->size |= tfx__BLOCK_IS_FREE;
}

static inline void tfx__block_set_prev_used(tfx_header *block) {
	block->size &= ~tfx__PREV_BLOCK_IS_FREE;
}


/*
	Push a block onto the segregated list of free blocks. Called when tfx_Free is called. Generally blocks are
	merged if possible before this is called
*/
static inline void tfx__push_block(tfx_allocator *allocator, tfx_header *block) {
	tfx_index fli;
	tfx_index sli;
	//Get the size class of the block
	tfx__map(tfx__do_size_class_callback(block), &fli, &sli);
	tfx_header *current_block_in_free_list = allocator->segregated_lists[fli][sli];
	//If you hit this assert then it's likely that at somepoint in your code you're trying to free an allocation
	//that was already freed or trying to free something that wasn't allocated by the allocator.
	TFX_ASSERT(block != current_block_in_free_list);
	//Insert the block into the list by updating the next and prev free blocks of
	//this and the current block in the free list. The current block in the free
	//list may well be the null_block in the allocator so this just means that this
	//block will be added as the first block in this class of free blocks.
	block->next_free_block = current_block_in_free_list;
	block->prev_free_block = &allocator->null_block;
	current_block_in_free_list->prev_free_block = block;

	allocator->segregated_lists[fli][sli] = block;
	//Flag the bitmaps to mark that this size class now contains a free block
	allocator->first_level_bitmap |= TFX_ONE << fli;
	allocator->second_level_bitmaps[fli] |= 1U << sli;
	if (allocator->first_level_bitmap & (TFX_ONE << fli)) {
		TFX_ASSERT(allocator->second_level_bitmaps[fli] > 0);
	}
	tfx__mark_block_as_free(block);
	allocator->stats.free += tfx__block_size(block);
	allocator->stats.free_blocks++;
	allocator->stats.blocks_in_use--;
	#ifdef TFX_EXTRA_DEBUGGING
	tfx__verify_lists(allocator);
	#endif
}

/*
	Remove a block from the segregated list in the allocator and return it. If there is a next free block in the size class
	then move it down the list, otherwise unflag the bitmaps as necessary. This is only called when we're trying to allocate
	some memory with tfx_Allocate and we've determined that there's a suitable free block in segregated_lists.
*/
static inline tfx_header *tfx__pop_block(tfx_allocator *allocator, tfx_index fli, tfx_index sli) {
	tfx_header *block = allocator->segregated_lists[fli][sli];

	//If the block in the segregated list is actually the null_block then something went very wrong.
	//Somehow the segregated lists had the end block assigned but the first or second level bitmaps
	//did not have the masks assigned
	TFX_ASSERT(block != &allocator->null_block);
	if (block->next_free_block && block->next_free_block != &allocator->null_block) {
		//If there are more free blocks in this size class then shift the next one down and terminate the prev_free_block
		allocator->segregated_lists[fli][sli] = block->next_free_block;
		allocator->segregated_lists[fli][sli]->prev_free_block = tfx__null_block(allocator);
	}
	else {
		//There's no more free blocks in this size class so flag the second level bitmap for this class to 0.
		allocator->segregated_lists[fli][sli] = tfx__null_block(allocator);
		allocator->second_level_bitmaps[fli] &= ~(1U << sli);
		if (allocator->second_level_bitmaps[fli] == 0) {
			//And if the second level bitmap is 0 then the corresponding bit in the first lebel can be zero'd too.
			allocator->first_level_bitmap &= ~(TFX_ONE << fli);
		}
	}
	if (allocator->first_level_bitmap & (TFX_ONE << fli)) {
		TFX_ASSERT(allocator->second_level_bitmaps[fli] > 0);
	}
	tfx__mark_block_as_used(block);
	#ifdef TFX_SAFEGUARDS
	block->allocator = allocator;
	#endif
	allocator->stats.free -= tfx__block_size(block);
	allocator->stats.free_blocks--;
	allocator->stats.blocks_in_use++;
	#ifdef TFX_EXTRA_DEBUGGING
	tfx__verify_lists(allocator);
	#endif
	return block;
}

/*
	Remove a block from the segregated list. This is only called when we're merging blocks together. The block is
	just removed from the list and marked as used and then merged with an adjacent block.
*/
static inline void tfx__remove_block_from_segregated_list(tfx_allocator *allocator, tfx_header *block) {
	tfx_index fli, sli;
	//Get the size class
	tfx__map(tfx__do_size_class_callback(block), &fli, &sli);
	tfx_header *prev_block = block->prev_free_block;
	tfx_header *next_block = block->next_free_block;
	TFX_ASSERT(prev_block);
	TFX_ASSERT(next_block);
	next_block->prev_free_block = prev_block;
	prev_block->next_free_block = next_block;
	if (allocator->segregated_lists[fli][sli] == block) {
		allocator->segregated_lists[fli][sli] = next_block;
		if (next_block == tfx__null_block(allocator)) {
			allocator->second_level_bitmaps[fli] &= ~(1U << sli);
			if (allocator->second_level_bitmaps[fli] == 0) {
				allocator->first_level_bitmap &= ~(1ULL << fli);
			}
		}
	}
	if (allocator->first_level_bitmap & (TFX_ONE << fli)) {
		TFX_ASSERT(allocator->second_level_bitmaps[fli] > 0);
	}
	tfx__mark_block_as_used(block);
	allocator->stats.free -= tfx__block_size(block);
	allocator->stats.free_blocks--;
	allocator->stats.blocks_in_use++;
	#ifdef TFX_EXTRA_DEBUGGING
	tfx__verify_lists(allocator);
	#endif
}

/*
	This function is called when tfx_Allocate is called. Once a free block is found then it will be split
	if the size + header overhead + the minimum block size (16b) is greater then the size of the free block.
	If not then it simply returns the free block as it is without splitting.
	If split then the trimmed amount is added back to the segregated list of free blocks.
*/
static inline tfx_header *tfx__maybe_split_block(tfx_allocator *allocator, tfx_header *block, tfx_size size, tfx_size remote_size) {
	//If you crash here it could be that you tried to free something that isn't actually a block allocation,
	//perhaps it's the first object in a list that was allocated like a zest store resource. So when that got
	//freed it could be added to the free block lists as a 0 sized block.
	TFX_ASSERT(!tfx__is_last_block_in_pool(block));
	tfx_size size_plus_overhead = size + tfx__BLOCK_POINTER_OFFSET + tfx__block_extension_size;
	if (size_plus_overhead + tfx__MINIMUM_BLOCK_SIZE >= tfx__block_size(block) - tfx__block_extension_size) {
		return block;
	}
	tfx_header *trimmed = (tfx_header*)((char*)tfx__block_user_ptr(block) + size + tfx__block_extension_size);
	trimmed->size = 0;
	tfx__set_block_size(trimmed, tfx__block_size(block) - size_plus_overhead);
	tfx_header *next_block = tfx__next_physical_block(block);
	tfx__set_prev_physical_block(next_block, trimmed);
	tfx__set_prev_physical_block(trimmed, block);
	tfx__set_block_size(block, size + tfx__block_extension_size);
	//Note if this callback calls back into reallocate or allocate functions then you will get a spin lock.
	tfx__do_split_block_callback;
	tfx__push_block(allocator, trimmed);
	return block;
}

//For splitting blocks when allocating to a specific memory alignment
static inline tfx_header *tfx__split_aligned_block(tfx_allocator *allocator, tfx_header *block, tfx_size size) {
	TFX_ASSERT(!tfx__is_last_block_in_pool(block));
	tfx_size size_minus_overhead = size - tfx__BLOCK_POINTER_OFFSET;
	tfx_header *trimmed = (tfx_header*)((char*)tfx__block_user_ptr(block) + size_minus_overhead);
	trimmed->size = 0;
	tfx__set_block_size(trimmed, tfx__block_size(block) - size);
	tfx_header *next_block = tfx__next_physical_block(block);
	tfx__set_prev_physical_block(next_block, trimmed);
	tfx__set_prev_physical_block(trimmed, block);
	tfx__set_block_size(block, size_minus_overhead);
	tfx__push_block(allocator, block);
#ifdef TFX_SAFEGUARDS
	trimmed->allocator = allocator;
#endif
	return trimmed;
}

/*
	This function is called when tfx_Free is called and the previous physical block is free. If that's the case
	then this function will merge the block being freed with the previous physical block then add that back into
	the segregated list of free blocks. Note that that happens in the tfx_Free function after attempting to merge
	both ways.
*/
static inline tfx_header *tfx__merge_with_prev_block(tfx_allocator *allocator, tfx_header *block) {
	TFX_ASSERT(!tfx__is_last_block_in_pool(block));
	tfx_header *prev_block = block->prev_physical_block;
	tfx__remove_block_from_segregated_list(allocator, prev_block);
	//Note if this callback calls back into reallocate or allocate functions then you will get a spin lock.
	tfx__do_merge_prev_callback;
	tfx__set_block_size(prev_block, tfx__block_size(prev_block) + tfx__block_size(block) + tfx__BLOCK_POINTER_OFFSET);
	tfx_header *next_block = tfx__next_physical_block(block);
	tfx__set_prev_physical_block(next_block, prev_block);
	tfx__zero_block(block);
	return prev_block;
}

/*
	This function might be called when tfx_Free is called to free a block. If the block being freed is not the last
	physical block then this function is called and if the next block is free then it will be merged.
*/
static inline void tfx__merge_with_next_block(tfx_allocator *allocator, tfx_header *block) {
	tfx_header *next_block = tfx__next_physical_block(block);
	TFX_ASSERT(next_block->prev_physical_block == block);	//could be potentional memory corruption. Check that you're not writing outside the boundary of the block size
	TFX_ASSERT(!tfx__is_last_block_in_pool(next_block));
	tfx__remove_block_from_segregated_list(allocator, next_block);
	//Note if this callback calls back into reallocate or allocate functions then you will get a spin lock.
	tfx__do_merge_next_callback;
	tfx__set_block_size(block, tfx__block_size(next_block) + tfx__block_size(block) + tfx__BLOCK_POINTER_OFFSET);
	tfx_header *block_after_next = tfx__next_physical_block(next_block);
	tfx__set_prev_physical_block(block_after_next, block);
	tfx__zero_block(next_block);
}

static inline tfx_header *tfx__find_free_block(tfx_allocator *allocator, tfx_size size, tfx_size remote_size) {
	tfx_index fli;
	tfx_index sli;
	tfx__map(tfx__map_size, &fli, &sli);
	//Note that there may well be an appropriate size block in the class but that block may not be at the head of the list
	//In this situation we could opt to loop through the list of the size class to see if there is an appropriate size but instead
	//we stick to the paper and just move on to the next class up to keep a O1 speed at the cost of some extra fragmentation
	if (tfx__has_free_block(allocator, fli, sli) && tfx__do_size_class_callback(allocator->segregated_lists[fli][sli]) >= tfx__map_size) {
		tfx_header *block = tfx__pop_block(allocator, fli, sli);
		return block;
	}
	if (sli == tfx__SECOND_LEVEL_INDEX_COUNT - 1) {
		sli = -1;
	}
	else {
		sli = tfx__find_next_size_up(allocator->second_level_bitmaps[fli], sli);
	}
	if (sli == -1) {
		fli = tfx__find_next_size_up(allocator->first_level_bitmap, fli);
		if (fli > -1) {
			sli = tfx__scan_forward(allocator->second_level_bitmaps[fli]);
			tfx_header *block = tfx__pop_block(allocator, fli, sli);
			tfx_header *split_block = tfx__call_maybe_split_block;
			return split_block;
		}
	}
	else {
		tfx_header *block = tfx__pop_block(allocator, fli, sli);
		tfx_header *split_block = tfx__call_maybe_split_block;
		return split_block;
	}

	return 0;
}

//--End of header declarations
#if defined(TFX_ALLOCATOR_IMPLEMENTATION)

//Definitions
//Distance from the user allocation pointer (block + tfx__BLOCK_POINTER_OFFSET) to the remote extension (block + sizeof(tfx_header)):
//equals sizeof(void*) * 2 (16 on 64-bit, 8 on 32-bit / wasm32)
#define tfx__BLOCK_EXTENSION_OFFSET (sizeof(tfx_header) - tfx__BLOCK_POINTER_OFFSET)

tfxAPI void* tfx_BlockUserExtensionPtr(const tfx_header *block) {
	return (char*)block + sizeof(tfx_header);
}

tfxAPI void* tfx_AllocationFromExtensionPtr(const void *block) {
	return (void*)((char*)block - tfx__BLOCK_EXTENSION_OFFSET);
}

tfx_allocator *tfx_InitialiseAllocator(void *memory) {
	if (!memory) {
		TFX_PRINT_ERROR("Allocator: the memory pointer passed in to the initialiser was NULL, did it allocate properly?");
		return 0;
	}

	tfx_allocator *allocator = (tfx_allocator*)memory;
	memset(allocator, 0, sizeof(tfx_allocator));
	allocator->null_block.next_free_block = &allocator->null_block;
	allocator->null_block.prev_free_block = &allocator->null_block;
	allocator->minimum_allocation_size = tfx__MINIMUM_BLOCK_SIZE;

	//Point all of the segregated list array pointers to the empty block
	for (tfx_uint i = 0; i < tfx__FIRST_LEVEL_INDEX_COUNT; i++) {
		for (tfx_uint j = 0; j < tfx__SECOND_LEVEL_INDEX_COUNT; j++) {
			allocator->segregated_lists[i][j] = &allocator->null_block;
		}
	}

	allocator->get_block_size_callback = tfx__block_size;
	allocator->merge_next_callback = tfx__null_merge_callback;
	allocator->merge_prev_callback = tfx__null_merge_callback;
	allocator->split_block_callback = tfx__null_split_callback;
	allocator->add_pool_callback = tfx__null_add_pool_callback;
	allocator->unable_to_reallocate_callback = tfx__null_unable_to_reallocate_callback;

	return allocator;
}

tfx_allocator *tfx_InitialiseAllocatorWithPool(void *memory, tfx_size size) {
	tfx_size array_offset = sizeof(tfx_allocator);
	if (size < array_offset + tfx__MEMORY_ALIGNMENT) {
		TFX_PRINT_ERROR("Allocator: tried to initialise an allocator with a memory allocation that is too small. It must be at least %zu bytes.", array_offset + tfx__MEMORY_ALIGNMENT);
		return 0;
	}

	tfx_allocator *allocator = tfx_InitialiseAllocator(memory);
	if (!allocator) {
		return 0;
	}

	tfx_AddPool(allocator, tfx_GetPool(allocator), size - tfx_AllocatorSize());
	return allocator;
}

tfx_size tfx_AllocatorSize(void) {
	return sizeof(tfx_allocator);
}

void tfx_SetMinimumAllocationSize(tfx_allocator *allocator, tfx_size size) {
	TFX_ASSERT(allocator->minimum_allocation_size == tfx__MINIMUM_BLOCK_SIZE);		//You cannot change this once set
	TFX_ASSERT(tfx__is_pow2(size));													//Size must be a power of 2
	allocator->minimum_allocation_size = tfx__Max(tfx__MINIMUM_BLOCK_SIZE, size);
}

tfx_pool *tfx_GetPool(tfx_allocator *allocator) {
	return (tfx_pool*)((char*)allocator + tfx_AllocatorSize());
}

tfx_pool *tfx_AddPool(tfx_allocator *allocator, void *memory, tfx_size size) {
	tfx__lock_thread_access(allocator);

	TFX_ASSERT(size <= tfx__MAXIMUM_BLOCK_SIZE && "Tried to add a memory pool that is larger then the maximum block size.");

	//Offset it back by the pointer size, we don't need the prev_physical block pointer as there is none
	//for the first block in the pool
	tfx_header *block = tfx__first_block_in_pool((const tfx_pool*)memory);
	//Set size to 0 to clear the block is free/prev block is free bits. Important as the tfx__set_block_size function
	//keeps these bits set.
	block->size = 0;
	//Leave room for an end block
	tfx__set_block_size(block, size - (tfx__BLOCK_POINTER_OFFSET)-tfx__BLOCK_SIZE_OVERHEAD);

	//Make sure it aligns
	tfx__set_block_size(block, tfx__align_size_down(tfx__block_size(block), tfx__MEMORY_ALIGNMENT));
	TFX_ASSERT(tfx__block_size(block) > tfx__MINIMUM_BLOCK_SIZE);
	tfx__block_set_free(block);
	tfx__block_set_prev_used(block);

	//Add a 0 sized block at the end of the pool to cap it off
	tfx_header *last_block = tfx__next_physical_block(block);
	last_block->size = 0;
	tfx__block_set_used(last_block);

	allocator->stats.capacity += tfx__block_size(block);
	last_block->prev_physical_block = block;
	allocator->stats.blocks_in_use++;
	tfx__push_block(allocator, block);

	tfx__unlock_thread_access(allocator);
	return (tfx_pool*)memory;
}

tfx_bool tfx_RemovePool(tfx_allocator *allocator, tfx_pool *pool) {
	tfx__lock_thread_access(allocator);
	tfx_header *block = tfx__first_block_in_pool(pool);

	if (tfx__is_free_block(block) && !tfx__next_block_is_free(block) && tfx__is_last_block_in_pool(tfx__next_physical_block(block))) {
		tfx__remove_block_from_segregated_list(allocator, block);
		tfx__unlock_thread_access(allocator);
		return 1;
	}
	#if defined(TFX_THREAD_SAFE)
	tfx__unlock_thread_access(allocator);
	TFX_PRINT_ERROR("Allocator: a pool can only be removed when it has one free block. It was possibly freed by another thread.");
	#else
	TFX_PRINT_ERROR("Allocator: a pool can only be removed when it has one free block.");
	#endif
	return 0;
}

void *tfx__allocate(tfx_allocator *allocator, tfx_size size, tfx_size remote_size) {
	tfx__lock_thread_access(allocator);
	size = tfx__adjust_size(size, tfx__MINIMUM_BLOCK_SIZE, tfx__MEMORY_ALIGNMENT);
	tfx_header *block = tfx__find_free_block(allocator, size, remote_size);

	if (block) {
		tfx__unlock_thread_access(allocator);
		return tfx__block_user_ptr(block);
	}

	//Not an error: tfxAllocate adds a pool and tries again
	tfx__unlock_thread_access(allocator);
	return 0;
}

void *tfx_Reallocate(tfx_allocator *allocator, void *ptr, tfx_size size) {
	tfx__lock_thread_access(allocator);

	if (ptr && size == 0) {
		tfx__unlock_thread_access(allocator);
		tfx_Free(allocator, ptr);
		return 0;
	}

	if (!ptr) {
		tfx__unlock_thread_access(allocator);
		return tfx__allocate(allocator, size, 0);
	}

	tfx_header *block = tfx__block_from_allocation(ptr);
	tfx_header *next_block = tfx__next_physical_block(block);
	void *allocation = 0;
	tfx_size current_size = tfx__block_size(block);
	tfx_size adjusted_size = tfx__adjust_size(size, allocator->minimum_allocation_size, tfx__MEMORY_ALIGNMENT);
	tfx_size combined_size = current_size + tfx__block_size(next_block);
	if ((!tfx__next_block_is_free(block) || adjusted_size > combined_size) && adjusted_size > current_size) {
		tfx_header *new_block = tfx__find_free_block(allocator, adjusted_size, 0);
		if (new_block) {
			allocation = tfx__block_user_ptr(new_block);
		}
		if (allocation) {
			tfx_size smallest_size = tfx__Min(current_size, size);
			memcpy(allocation, ptr, smallest_size);
			//Note if this callback calls back into reallocate or allocate then you will get a spin lock.
			tfx__do_unable_to_reallocate_callback;
			tfx__unlock_thread_access(allocator);
			tfx_Free(allocator, ptr);
			tfx__lock_thread_access(allocator);
		}
	} else {
		//Reallocation is possible
		if (adjusted_size > current_size) {
			tfx__merge_with_next_block(allocator, block);
			tfx__mark_block_as_used(block);
		}
		tfx_header *split_block = tfx__maybe_split_block(allocator, block, adjusted_size, 0);
		allocation = tfx__block_user_ptr(split_block);
	}

	tfx__unlock_thread_access(allocator);
	return allocation;
}

void *tfx_AllocateAligned(tfx_allocator *allocator, tfx_size size, tfx_size alignment) {
	tfx__lock_thread_access(allocator);
	tfx_size adjusted_size = tfx__adjust_size(size, allocator->minimum_allocation_size, alignment);
	tfx_size gap_minimum = sizeof(tfx_header);
	tfx_size size_with_gap = tfx__adjust_size(adjusted_size + alignment + gap_minimum, allocator->minimum_allocation_size, alignment);
	size_t aligned_size = (adjusted_size && alignment > tfx__MEMORY_ALIGNMENT) ? size_with_gap : adjusted_size;

	tfx_header *block = tfx__find_free_block(allocator, aligned_size, 0);

	if (block) {
		void *user_ptr = tfx__block_user_ptr(block);
		void *aligned_ptr = tfx__align_ptr(user_ptr, alignment);
		tfx_size gap = (tfx_size)((uintptr_t)aligned_ptr - (uintptr_t)user_ptr);

		/* If gap size is too small, offset to next aligned boundary. */
		if (gap && gap < gap_minimum)
		{
			tfx_size gap_remain = gap_minimum - gap;
			tfx_size offset = tfx__Max(gap_remain, alignment);
			const void* next_aligned = (void*)((uintptr_t)aligned_ptr + offset);

			aligned_ptr = tfx__align_ptr(next_aligned, alignment);
			gap = (tfx_size)((uintptr_t)aligned_ptr - (uintptr_t)user_ptr);
		}

		if (gap)
		{
			TFX_ASSERT(gap >= gap_minimum && "gap size too small");
			block = tfx__split_aligned_block(allocator, block, gap);
			tfx__block_set_used(block);
		}
		TFX_ASSERT(tfx__ptr_is_aligned(tfx__block_user_ptr(block), alignment));	//pointer not aligned to requested alignment
	}
	else {
		tfx__unlock_thread_access(allocator);
		return 0;
	}

	tfx__unlock_thread_access(allocator);
	return tfx__block_user_ptr(block);
}

int tfx_Free(tfx_allocator *allocator, void* allocation) {
	if (!allocation) return 0;
	tfx__lock_thread_access(allocator);
	tfx_header *block = tfx__block_from_allocation(allocation);
	#ifdef TFX_SAFEGUARDS
	//Asserting here means that there's probably been a mix up between a context allocator and a device allocator.
	TFX_ASSERT(block->allocator == allocator);
	#endif
	if (tfx__prev_is_free_block(block)) {
		TFX_ASSERT(block->prev_physical_block);		//Must be a valid previous physical block
		block = tfx__merge_with_prev_block(allocator, block);
	}
	if (tfx__next_block_is_free(block)) {
		tfx__merge_with_next_block(allocator, block);
	}
	tfx__push_block(allocator, block);
	tfx__unlock_thread_access(allocator);
	return 1;
}

tfxAPI void* tfx_PromoteLinearBlock(tfx_allocator *allocator, void* linear_alloc_mem, tfx_size used_size) {
	if (!allocator || !linear_alloc_mem || used_size == 0) {
		return 0;
	}

	if (used_size < tfx__MINIMUM_BLOCK_SIZE) {
		return 0;
	}

	tfx__lock_thread_access(allocator);

	tfx_header *block = tfx__block_from_allocation(linear_alloc_mem);
	#ifdef TFX_SAFEGUARDS
	TFX_ASSERT(allocator == block->allocator);	//allocator MUST match the block allocator
	#endif

	// Ensure the block is valid and currently in use.
	if (tfx__is_free_block(block)) {
		TFX_PRINT_ERROR("Allocator: cannot promote a block that is already free.");
		tfx__unlock_thread_access(allocator);
		return 0;
	}

	tfx_size original_block_size = tfx__block_size(block);
	tfx_size aligned_keep_size = tfx__adjust_size(used_size, tfx__MINIMUM_BLOCK_SIZE, tfx__MEMORY_ALIGNMENT);

	if (original_block_size <= aligned_keep_size + tfx__Max(tfx__MINIMUM_BLOCK_SIZE, allocator->minimum_allocation_size)) {
		// Not enough space to split, so we just "promote" the whole block by doing nothing.
		tfx__unlock_thread_access(allocator);
		return linear_alloc_mem;
	}

	tfx_header *next_block = tfx__next_physical_block(block);
	tfx_size new_free_block_size = (char *)next_block - ((char *)linear_alloc_mem + aligned_keep_size);
	tfx_header *trimmed_free_block = (tfx_header *)((char *)linear_alloc_mem + aligned_keep_size);

	new_free_block_size -= tfx__BLOCK_POINTER_OFFSET;
	tfx__set_block_size(trimmed_free_block, new_free_block_size);
	tfx__block_set_free(trimmed_free_block);
	tfx__set_block_size(block, aligned_keep_size);

	tfx__set_prev_physical_block(next_block, trimmed_free_block);
	tfx__set_prev_physical_block(trimmed_free_block, block);
	tfx__block_set_prev_used(trimmed_free_block);

	tfx_header *next_block_from_trimmed_block = tfx__next_physical_block(trimmed_free_block);
	tfx_header *next_block_from_promoted_block = tfx__next_physical_block(block);

	//Sanity checks to double check the blocks all connect up
	TFX_ASSERT(next_block_from_trimmed_block == next_block);
	TFX_ASSERT(next_block_from_promoted_block == trimmed_free_block);
	TFX_ASSERT(block == trimmed_free_block->prev_physical_block);
	TFX_ASSERT(trimmed_free_block == next_block->prev_physical_block);

	tfx__push_block(allocator, trimmed_free_block);

	tfx__unlock_thread_access(allocator);

	return linear_alloc_mem;
}

int tfx_SafeCopy(void *dst, void *src, tfx_size size) {
	tfx_header *block = tfx__block_from_allocation(dst);
	if (size > block->size) {
		assert(0);  //Trying to copy outside of the memory block
		return 0;
	}
	tfx_header *next_physical_block = tfx__next_physical_block(block);
	if ((char *)dst + size > (char *)next_physical_block) {
		assert(0);  //Trying to copy outside of the memory block
		return 0;
	}
	memcpy(dst, src, size);
	return 1;
}

int tfx_SafeCopyBlock(void *dst_block_start, void *dst, const void *src, tfx_size size) {
	tfx_header *block = tfx__block_from_allocation(dst_block_start);
	tfx_header *next_physical_block = tfx__next_physical_block(block);
	if ((char *)dst + size > (char *)next_physical_block) {
		assert(0);  //Trying to copy outside of the memory block
		return 0;
	}
	memcpy(dst, src, size);
	return 1;
}

int tfx_SafeMemset(void *allocation, void *dst, int value, tfx_size size) {
	tfx_header *block = tfx__block_from_allocation(allocation);
	tfx_header *next_physical_block = tfx__next_physical_block(block);
	ptrdiff_t diff_check = (ptrdiff_t)((char *)dst + size) - (ptrdiff_t)next_physical_block;
	if (diff_check > 0) {
		return 0;
	}
	memset(dst, value, size);
	next_physical_block = tfx__next_physical_block(block);
	return 1;
}

//Walks the physical block chain of a single pool and asserts the structural invariants that
//tfx__verify_lists cannot see:
//  - every block's size is aligned to tfx__MEMORY_ALIGNMENT
//  - the chain is linked correctly: block->next_physical_block->prev_physical_block == block
//  - boundary tags are coherent: this block's BLOCK_IS_FREE matches the next block's PREV_BLOCK_IS_FREE
//  - no two adjacent free blocks exist (they should have been merged on free)
//  - the terminating sentinel has size 0 and points back at the last real block
//Use alongside tfx__verify_lists for the most thorough corruption check. The pool argument is the
//pointer originally returned from tfx_AddPool / tfx_GetPool.
void tfx_VerifyPool(tfx_allocator *allocator, const tfx_pool *pool) {
	tfx_header *block = tfx__first_block_in_pool(pool);
	tfx_header *prev = 0;
	int safety = 0;
	while (!tfx__is_last_block_in_pool(block)) {
		tfx_size block_size = tfx__do_size_class_callback(block);
		//Block size must be a multiple of the memory alignment
		TFX_ASSERT(tfx__is_aligned(block_size, tfx__MEMORY_ALIGNMENT));
		if (prev) {
			//Physical chain link: this block must point back to the block we walked from
			TFX_ASSERT(block->prev_physical_block == prev);
			//Boundary tag coherence: PREV_BLOCK_IS_FREE on this block must match prev's actual free state
			tfx_bool prev_was_free = tfx__is_free_block(prev);
			tfx_bool prev_flag_says_free = tfx__prev_is_free_block(block);
			TFX_ASSERT(prev_was_free == (tfx_bool)(prev_flag_says_free != 0));
			//Two consecutive free blocks should never exist - they should have been merged on free
			if (prev_was_free) {
				TFX_ASSERT(!tfx__is_free_block(block));
			}
		} else {
			//First block in a pool has no previous physical block, so its PREV_BLOCK_IS_FREE flag must be clear
			TFX_ASSERT(!tfx__prev_is_free_block(block));
		}
		prev = block;
		block = tfx__next_physical_block(block);
		TFX_ASSERT(++safety < 10000000);
	}
	//Sentinel: size 0, marked as used, points back at the last real block, and its PREV_BLOCK_IS_FREE
	//flag still has to agree with prev's free state.
	TFX_ASSERT(tfx__is_used_block(block));
	if (prev) {
		TFX_ASSERT(block->prev_physical_block == prev);
		tfx_bool prev_was_free = tfx__is_free_block(prev);
		tfx_bool prev_flag_says_free = tfx__prev_is_free_block(block);
		TFX_ASSERT(prev_was_free == (tfx_bool)(prev_flag_says_free != 0));
	}
}

tfx_pool_stats_t tfx_CreateMemorySnapshot(const tfx_pool *pool) {
	tfx_pool_stats_t stats = { 0 };
	tfx_header *current_block = tfx__first_block_in_pool(pool);;
	while (!tfx__is_last_block_in_pool(current_block)) {
		if (tfx__is_free_block(current_block)) {
			stats.free_blocks++;
			stats.free_size += tfx__block_size(current_block);
		} else {
			stats.used_blocks++;
			stats.used_size += tfx__block_size(current_block);
		}
		current_block = tfx__next_physical_block(current_block);
	}
	if (tfx__is_free_block(current_block)) {
		stats.free_blocks++;
		stats.free_size += tfx__block_size(current_block);
	} else if (tfx__block_size(current_block) > 0) {
		stats.used_blocks++;
		stats.used_size += tfx__block_size(current_block);
	}
	return stats;
}

/*
	Standard callbacks, you can copy paste these to replace with your own as needed to add any extra functionality
	that you might need
*/
void tfx__remote_merge_next_callback(void *remote_user_data, tfx_header *block, tfx_header *next_block) {
	tfx_remote_header *remote_block = (tfx_remote_header*)tfx_BlockUserExtensionPtr(block);
	tfx_remote_header *next_remote_block = (tfx_remote_header*)tfx_BlockUserExtensionPtr(next_block);
	remote_block->size += next_remote_block->size;
	next_remote_block->memory_offset = 0;
	next_remote_block->size = 0;
}

void tfx__remote_merge_prev_callback(void *remote_user_data, tfx_header *prev_block, tfx_header *block) {
	tfx_remote_header *remote_block = (tfx_remote_header*)tfx_BlockUserExtensionPtr(block);
	tfx_remote_header *prev_remote_block = (tfx_remote_header*)tfx_BlockUserExtensionPtr(prev_block);
	prev_remote_block->size += remote_block->size;
	remote_block->memory_offset = 0;
	remote_block->size = 0;
}

tfx_size tfx__get_remote_size(const tfx_header *block) {
	tfx_remote_header *remote_block = (tfx_remote_header*)tfx_BlockUserExtensionPtr(block);
	return remote_block->size;
}

void *tfx_Allocate(tfx_allocator *allocator, tfx_size size) {
	return tfx__allocate(allocator, size, 0);
}

void tfx_SetBlockExtensionSize(tfx_allocator *allocator, tfx_size size) {
	TFX_ASSERT(allocator->block_extension_size == 0);	//You cannot change this once set
	allocator->block_extension_size = tfx__align_size_up(size, tfx__MEMORY_ALIGNMENT);
}

tfx_size tfx_CalculateRemoteBlockPoolSize(tfx_allocator *allocator, tfx_size remote_pool_size) {
	TFX_ASSERT(allocator->block_extension_size);	//You must set the block extension size first
	TFX_ASSERT(allocator->minimum_allocation_size);		//You must set the number of bytes per block
	//Every remote unit could be an allocation of its own: its local block, the overhead of splitting it off and the smallest
	//remainder a split leaves. With less, the local pool runs out first and the last remote block can't be split off
	const tfx_size per_unit = tfx__adjust_size(allocator->block_extension_size + tfx__BLOCK_POINTER_OFFSET, tfx__MINIMUM_BLOCK_SIZE, tfx__MEMORY_ALIGNMENT)
		+ tfx__BLOCK_POINTER_OFFSET + allocator->block_extension_size + tfx__MINIMUM_BLOCK_SIZE;
	return per_unit * (remote_pool_size / allocator->minimum_allocation_size) + tfx__BLOCK_POINTER_OFFSET + tfx__BLOCK_SIZE_OVERHEAD + tfx__MEMORY_ALIGNMENT;
}

void tfx_AddRemotePool(tfx_allocator *allocator, void *block_memory, tfx_size block_memory_size, tfx_size remote_pool_size) {
	TFX_ASSERT(allocator->add_pool_callback);	//You must set all the necessary callbacks to handle remote memory management
	TFX_ASSERT(allocator->get_block_size_callback);
	TFX_ASSERT(allocator->merge_next_callback);
	TFX_ASSERT(allocator->merge_prev_callback);
	TFX_ASSERT(allocator->split_block_callback);
	TFX_ASSERT(allocator->get_block_size_callback != tfx__block_size);	//Make sure you initialise the remote allocator with tfx_InitialiseAllocatorForRemote

	void *block = tfx_BlockUserExtensionPtr(tfx__first_block_in_pool((tfx_pool*)block_memory));
	tfx__do_add_pool_callback;
	tfx_AddPool(allocator, block_memory, block_memory_size);
}

tfx_allocator *tfx_InitialiseAllocatorForRemote(void *memory) {
	if (!memory) {
		TFX_PRINT_ERROR("Allocator: the memory pointer passed in to the initialiser was NULL, did it allocate properly?");
		return 0;
	}

	tfx_allocator *allocator = tfx_InitialiseAllocator(memory);
	if (!allocator) {
		return 0;
	}

	allocator->get_block_size_callback = tfx__get_remote_size;
	allocator->merge_next_callback = tfx__remote_merge_next_callback;
	allocator->merge_prev_callback = tfx__remote_merge_prev_callback;

	return allocator;
}

void *tfx_AllocateRemote(tfx_allocator *allocator, tfx_size remote_size) {
	TFX_ASSERT(allocator->minimum_allocation_size > 0);
	remote_size = tfx__Max(remote_size, allocator->minimum_allocation_size);
	void* allocation = tfx__allocate(allocator, (remote_size / allocator->minimum_allocation_size) * (allocator->block_extension_size + tfx__BLOCK_POINTER_OFFSET), remote_size);
	return allocation ? (char*)allocation + tfx__BLOCK_EXTENSION_OFFSET : 0;
}


int tfx_FreeRemote(tfx_allocator *allocator, void* block_extension) {
	void *allocation = (char*)block_extension - tfx__BLOCK_EXTENSION_OFFSET;
	return tfx_Free(allocator, allocation);
}

int tfx_InitialiseLinearAllocator(tfx_linear_allocator_t *allocator, void *memory, tfx_size size) {
	if (!memory) {
		TFX_PRINT_ERROR("Allocator: the memory pointer passed in to the initialiser was NULL, did it allocate properly?");
		memset(allocator, 0, sizeof(tfx_linear_allocator_t));
		return 0;
	}
	if (size <= tfx__MINIMUM_BLOCK_SIZE) {
		TFX_PRINT_ERROR("Allocator: a linear allocator must be bigger than %i bytes.", (int)tfx__MINIMUM_BLOCK_SIZE);
		memset(allocator, 0, sizeof(tfx_linear_allocator_t));
		return 0;
	}
	allocator->data = memory;
	allocator->buffer_size = size;
	allocator->current_offset = 0;
	allocator->user_data = 0;
	allocator->next = 0;
	return 1;
}

void tfx_ResetLinearAllocator(tfx_linear_allocator_t *allocator) {
	while (allocator) {
		allocator->current_offset = 0;
		allocator = allocator->next;
	}
}

void *tfx_LinearAllocation(tfx_linear_allocator_t *allocator, tfx_size size_requested) {
	if (!allocator) return NULL;
	void *aligned_address = NULL;

	while (allocator) {
		tfx_size alignment = sizeof(void *);

		char *current_ptr = (char *)allocator->data + allocator->current_offset;
		aligned_address = (void *)(((uintptr_t)current_ptr + alignment - 1) & ~(alignment - 1));

		tfx_size new_offset = (tfx_size)((char *)aligned_address - (char *)allocator->data) + size_requested;

		if (new_offset > allocator->buffer_size) {
			if (!allocator->next) {
				TFX_PRINT_ERROR("Allocator: out of memory in a linear allocator.");
				return NULL;
			} else {
				allocator = allocator->next;
				continue;
			}
		}

		allocator->current_offset = new_offset;
		break;
	}
	return aligned_address;
}

tfx_size tfx_GetMarker(tfx_linear_allocator_t *allocator) {
	TFX_ASSERT(allocator);     //Not a valid allocator!
	return allocator->current_offset;
}

void tfx_ResetToMarker(tfx_linear_allocator_t *allocator, tfx_size marker) {
	TFX_ASSERT(allocator);     //Not a valid allocator!
	//marker point not valid!
	TFX_ASSERT(marker <= allocator->current_offset && marker <= allocator->buffer_size);     //Not a valid allocator!
	allocator->current_offset = marker;
}

void tfx_SetLinearAllocatorUserData(tfx_linear_allocator_t *allocator, void *user_data) {
	TFX_ASSERT(allocator);     //Not a valid allocator!
	allocator->user_data = user_data;
}

void tfx_AddNextLinearAllocator(tfx_linear_allocator_t *allocator, tfx_linear_allocator_t *next) {
	while (allocator) {
		TFX_ASSERT(allocator != next);
		if (!allocator->next) {
			allocator->next = next;
			return;
		}
		allocator = allocator->next;
	}
	TFX_ASSERT(0 && "Unable to add next allocator, allocators may be currupted!");
}

tfx_size tfx_GetLinearAllocatorCapacity(tfx_linear_allocator_t *allocator) {
	tfx_size size = 0;
	while (allocator) {
		size += allocator->buffer_size;
		allocator = allocator->next;
	}
	return size;
}

#endif //TFX_IMPLEMENTATION

#ifdef __cplusplus
}
#endif

size_t tfxGetNextPower(size_t n);
bool tfxAddHostMemoryPool(size_t size);
void *tfxAllocate(size_t size);
void *tfxReallocate(void *memory, size_t size);
void *tfxAllocateAligned(size_t size, size_t alignment);
tfxINTERNAL void tfx__free_handle(tfx_allocator *allocator, void *handle);
tfxINTERNAL void tfx__scan_memory_and_free_resources(tfxU32 *freed_counts);
tfxINTERNAL void tfx__reset_object_callbacks();
tfxINTERNAL void tfx__print_block_info(tfx_allocator *allocator, void *allocation, tfx_header *current_block);
tfxAPI void tfxPrintMemoryBlocks(tfx_allocator *allocator, tfx_header *first_block, bool output_all);
//Do a safe copy where checks are made to ensure that the boundaries of the memory block being copied to are respected
//This assumes that dst is the start address of the block. If you're copying to a range that is offset from the beginning
//of the block then you can use tfx_SafeCopyBlock instead.
tfx_allocator *tfxGetAllocator();

//---------------------------------------
//End of allocator code
//---------------------------------------

//--------------------------------------------------------------
//Macros

#define tfxTWO63 0x8000000000000000u 
#define tfxTWO64f 1.8446744073709552E19		//tfxTWO63 * 2
#define tfxPI 3.14159265359f
#define tfxHALFPI 1.570796f
#define tfxPI2 6.283185307f 
#define tfxINVTWOPI 0.1591549f
#define tfxTHREEHALFPI 4.7123889f
#define tfxGOLDEN_ANGLE 2.39996323f			//pi * (3 - sqrt(5))
#define tfxQUARTERPI 0.7853982f
#define tfx720Radians 12.56638f
#define tfx360Radians 6.28319f
#define tfx180Radians 3.14159f
#define tfx90Radians 1.5708f
#define tfx270Radians 4.71239f
#define tfxNL u8"\n"
#define tfxOSCILLATOR_SIN(t, frequency, amplitude) 0.5f + sinf((t) * (frequency) * 6.28318f) * (amplitude)
#define tfxOSCILLATOR_WIDE_SIN(t, frequency, amplitude) tfxWideAdd(tfxWIDEHALF.m, tfxWideMul(tfxWideSin(tfxWideMul(tfxWideMul(t, frequency), tfxWIDEPI2.m)), amplitude))
//Applies a compiled oscillator to a sampled graph value. Composed exactly like the scalar samplers do it, which
//is also what the editor plots: offset_x shifts the phase, and offset_y lifts the multiplier before it scales the
//value rather than being added to the result afterwards.
#define tfxOSCILLATOR_WIDE_APPLY(value, t, oscillator) tfxWideMul(value, tfxWideAdd(tfxOSCILLATOR_WIDE_SIN(tfxWideAdd(t, (oscillator).offset_x), (oscillator).frequency, (oscillator).amplitude), (oscillator).offset_y))
#define tfxMIN_SEGMENT_COUNT 32 
#define tfxMAX_SEGMENT_COUNT 1024 
#ifdef TFX_DISABLE_TIPS
#define tfxTIP(message, ...)
#else
#define tfxTIP(message, ...) tfxPrint("TimelineFX tip: " message, ##__VA_ARGS__)
#endif

#define tfxMAX_FRAME 20000.f
#define tfxLOD_NODE_COUNT 4
#define tfxLOD_MAX_DISTANCE 1000000.f
#define tfxCOLOR_RAMP_WIDTH 256
#define tfxINVALID 0xFFFFFFFF
#define tfxSPAWN_LOCATION_SLOT_BITS 20
#define tfxSPAWN_LOCATION_SLOT_MASK ((1u << tfxSPAWN_LOCATION_SLOT_BITS) - 1)
#define tfxEFFECT_SLOT_BITS 16
#define tfxEFFECT_SLOT_MASK ((1u << tfxEFFECT_SLOT_BITS) - 1)
#define tfxUNINIT_MAGIC 0xDEADBEEF
#define tfxSTRUCT_IDENTIFIER 0x71F8
#define tfxINIT_MAGIC(struct_type) (struct_type | tfxSTRUCT_IDENTIFIER);

#define tfxMin(a, b) (((a) < (b)) ? (a) : (b))
#define tfxMax(a, b) (((a) > (b)) ? (a) : (b))
#define tfxArrayCount(Array) (sizeof(Array) / sizeof((Array)[0]))

#ifndef tfxREALLOCATE
#define tfxALLOCATE(size) tfxAllocate(size)
#define tfxALLOCATE_ALIGNED(size, alignment) tfxAllocateAligned(size, alignment)
#define tfxREALLOCATE(ptr, size) tfxReallocate(ptr, size)
#endif

#ifndef tfxFREE
#define tfxFREE(memory) tfx_Free(tfxGetAllocator(), memory)
#endif

//The most layers a library can define, see timelinefx.h
#ifndef tfxLAYERS
#define tfxLAYERS 64
#endif

/*
Helper macro to place inside a for loop, for example:
for(tfxEachLayer)
You can then use layer inside the loop to get the current layer
*/
#define tfxEachLayer int layer = 0; layer != tfxLAYERS; ++layer

//----------------------------------------------------------
//Forward declarations

typedef struct tfx_effect_descriptor_s tfx_effect_descriptor_t;
typedef struct tfx_stage_s tfx_stage_t;
typedef struct tfx_effect_template_s tfx_effect_template_t;
typedef struct tfx_library_s tfx_library_t;
typedef struct tfx_animation_manager_s tfx_animation_manager_t;

union tfxUInt10bit
{
	struct
	{
		int x : 10;
		int y : 10;
		int z : 10;
		int w : 2;
	} data;
	tfxU32 pack;
};


//Section: OS_Specific_Functions

//False for a file, a broken path, or anything the process cannot stat
bool tfx__path_is_folder(const char *path);

#ifdef _WIN32
FILE *tfx__open_file(const char *file_name, const char *mode);

tfxINTERNAL inline tfxU32 tfx_AtomicAdd32(tfxU32 volatile *value, tfxU32 amount_to_add) {
	tfxU32 result = _InterlockedExchangeAdd((long *)value, amount_to_add);
	return result;
}
#else
FILE *tfx__open_file(const char *file_name, const char *mode);

inline tfxU32 tfx_AtomicAdd32(tfxU32 volatile *value, tfxU32 amount_to_add) {
	return __sync_fetch_and_add(value, amount_to_add);
}
#endif

#ifdef _WIN32
// Implemented in timelinefx.cpp â€” the QueryPerformanceCounter path needs
// <Windows.h>. The Apple/Linux timers below have no such dependency.
tfxU32 tfx_Millisecs(void);
#elif defined(__APPLE__)
#include <mach/mach_time.h>
tfxINTERNAL inline tfxU32 tfx_Millisecs(void) {
	static mach_timebase_info_data_t timebase_info;
	if (timebase_info.denom == 0) {
		mach_timebase_info(&timebase_info);
	}

	uint64_t time_ns = mach_absolute_time() * timebase_info.numer / timebase_info.denom;
	tfxU32 ms = (tfxU32)(time_ns / 1000000);
	return (tfxU32)ms;
}
#else
tfxINTERNAL inline tfxU32 tfx_Millisecs(void) {
	struct timespec now;
	clock_gettime(CLOCK_MONOTONIC, &now);
	tfxU64 milliseconds = (tfxU64)now.tv_sec * 1000ull + (tfxU64)(now.tv_nsec / 1000000);
	return (tfxU32)milliseconds;
}
#endif

// --Pocket_Hasher, converted to c from Stephen Brumme's XXHash code (https://github.com/stbrumme/xxhash) by Peter Rigby
/*
	MIT License Copyright (c) 2018 Stephan Brumme
	Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions:
	The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software.
	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.  */
#define tfx__PRIME1 11400714785074694791ULL
#define tfx__PRIME2 14029467366897019727ULL
#define tfx__PRIME3 1609587929392839161ULL
#define tfx__PRIME4 9650029242287828579ULL
#define tfx__PRIME5 2870177450012600261ULL

enum { tfx__HASH_MAX_BUFFER_SIZE = 31 + 1 };

typedef struct tfx_hasher_s {
	tfxU64      state[4];
	unsigned char buffer[tfx__HASH_MAX_BUFFER_SIZE];
	tfxU64      buffer_size;
	tfxU64      total_length;
} tfx_hasher_t;

tfxINTERNAL inline tfxU64 tfx__hash_rotate_left(tfxU64 x, unsigned char bits) {
	return (x << bits) | (x >> (64 - bits));
}
tfxINTERNAL inline tfxU64 tfx__hash_process_single(tfxU64 previous, tfxU64 input) {
	return tfx__hash_rotate_left(previous + input * tfx__PRIME2, 31) * tfx__PRIME1;
}
tfxINTERNAL inline void tfx__hasher_process(const void *data, tfxU64 *state0, tfxU64 *state1, tfxU64 *state2, tfxU64 *state3) {
	tfxU64 blocks[4];
	memcpy(blocks, data, sizeof(tfxU64) * 4);
	*state0 = tfx__hash_process_single(*state0, blocks[0]);
	*state1 = tfx__hash_process_single(*state1, blocks[1]);
	*state2 = tfx__hash_process_single(*state2, blocks[2]);
	*state3 = tfx__hash_process_single(*state3, blocks[3]);
}
tfxINTERNAL inline int tfx__hasher_add(tfx_hasher_t *hasher, const void *input, tfxU64 length)
{
	if (!input || length == 0) return 0;

	hasher->total_length += length;
	unsigned char *data = (unsigned char *)input;
	tfxU64 buffer_size = hasher->buffer_size;

	//The length test lets gcc see that a constant length too big for the buffer never takes this branch
	if (length < tfx__HASH_MAX_BUFFER_SIZE && buffer_size + length < tfx__HASH_MAX_BUFFER_SIZE)
	{
		while (length-- > 0)
			hasher->buffer[buffer_size++] = *data++;
		hasher->buffer_size = buffer_size;
		return 1;
	}

	const unsigned char *stop = data + length;
	const unsigned char *stopBlock = stop - tfx__HASH_MAX_BUFFER_SIZE;

	if (buffer_size > 0)
	{
		while (buffer_size < tfx__HASH_MAX_BUFFER_SIZE)
			hasher->buffer[buffer_size++] = *data++;

		tfx__hasher_process(hasher->buffer, &hasher->state[0], &hasher->state[1], &hasher->state[2], &hasher->state[3]);
	}

	tfxU64 s0 = hasher->state[0], s1 = hasher->state[1], s2 = hasher->state[2], s3 = hasher->state[3];
	while (data <= stopBlock)
	{
		tfx__hasher_process(data, &s0, &s1, &s2, &s3);
		data += 32;
	}
	hasher->state[0] = s0; hasher->state[1] = s1; hasher->state[2] = s2; hasher->state[3] = s3;

	buffer_size = (tfxU64)(stop - data);
	for (tfxU64 i = 0; i < buffer_size; i++)
		hasher->buffer[i] = data[i];
	hasher->buffer_size = buffer_size;

	return 1;
}

tfxINTERNAL tfxU64 tfx__get_hash(tfx_hasher_t *hasher)
{
	tfxU64 result;
	if (hasher->total_length >= tfx__HASH_MAX_BUFFER_SIZE)
	{
		result = tfx__hash_rotate_left(hasher->state[0], 1) +
			tfx__hash_rotate_left(hasher->state[1], 7) +
			tfx__hash_rotate_left(hasher->state[2], 12) +
			tfx__hash_rotate_left(hasher->state[3], 18);
		result = (result ^ tfx__hash_process_single(0, hasher->state[0])) * tfx__PRIME1 + tfx__PRIME4;
		result = (result ^ tfx__hash_process_single(0, hasher->state[1])) * tfx__PRIME1 + tfx__PRIME4;
		result = (result ^ tfx__hash_process_single(0, hasher->state[2])) * tfx__PRIME1 + tfx__PRIME4;
		result = (result ^ tfx__hash_process_single(0, hasher->state[3])) * tfx__PRIME1 + tfx__PRIME4;
	} else
	{
		result = hasher->state[2] + tfx__PRIME5;
	}

	result += hasher->total_length;
	const unsigned char *data = hasher->buffer;
	const unsigned char *stop = data + hasher->buffer_size;
	for (; data + 8 <= stop; data += 8)
		result = tfx__hash_rotate_left(result ^ tfx__hash_process_single(0, *(tfxU64 *)data), 27) * tfx__PRIME1 + tfx__PRIME4;
	if (data + 4 <= stop)
	{
		result = tfx__hash_rotate_left(result ^ (*(tfxU32 *)data) * tfx__PRIME1, 23) * tfx__PRIME2 + tfx__PRIME3;
		data += 4;
	}
	while (data != stop)
		result = tfx__hash_rotate_left(result ^ (*data++) * tfx__PRIME5, 11) * tfx__PRIME1;
	result ^= result >> 33;
	result *= tfx__PRIME2;
	result ^= result >> 29;
	result *= tfx__PRIME3;
	result ^= result >> 32;
	return result;
}

tfxAPI_EDITOR inline void tfx__hash_initialise(tfx_hasher_t *hasher, tfxU64 seed) {
	hasher->state[0] = seed + tfx__PRIME1 + tfx__PRIME2; hasher->state[1] = seed + tfx__PRIME2; hasher->state[2] = seed; hasher->state[3] = seed - tfx__PRIME1; hasher->buffer_size = 0; hasher->total_length = 0;
}

//The only command you need for the hasher. Just used internally by the hash map.
tfxAPI tfxKey tfx_Hash(tfx_hasher_t *hasher, const void *input, tfxU64 length, tfxU64 seed);
//-- End of Pocket Hasher

//----------------------------------------------------------
//Section: SIMD_defines
//----------------------------------------------------------

#define tfx128SetConst(value) {value, value, value, value}

//Half float conversion on x86 needs the F16C instruction set. MSVC exposes the intrinsics from immintrin.h
//regardless of the /arch setting, but gcc and clang refuse to compile them unless the target actually enables
//F16C (-mf16c, or anything that implies it such as -march=native on a modern cpu). Rather than force every
//project that includes TimelineFX to add the compiler flag, detect it here and fall back to a scalar
//implementation when it's not available. Define tfxF16C to declare that the hardware instructions can be used.
#if defined(tfxX86)
//MSVC never defines __F16C__ so it can only be inferred: /arch:AVX2 (__AVX2__) guarantees F16C on real
//hardware. Plain MSVC builds happily COMPILE the F16C intrinsics at any /arch setting, which is exactly
//why they can't be used as the signal - the instructions would crash at runtime on pre-Ivy-Bridge CPUs.
#if defined(__F16C__) || (defined(_MSC_VER) && !defined(__clang__) && defined(__AVX2__))
#define tfxF16C
#endif
#endif

#if !defined(tfxF16C) && defined(tfxX86)
//Software float <-> half conversion, used when the compiler hasn't been told that F16C is available.
//Round to nearest even, matching what _mm_cvtps_ph with _MM_FROUND_TO_NEAREST_INT does.
tfxINTERNAL inline tfxU16 tfx__float_to_half_scalar(float value) {
	union { float f; tfxU32 u; } input;
	input.f = value;
	tfxU32 sign = (input.u >> 16) & 0x8000;
	tfxU32 exponent_and_mantissa = input.u & 0x7fffffff;
	tfxU32 exponent = exponent_and_mantissa >> 23;

	if (exponent_and_mantissa >= 0x47800000) {
		//Too large for a half, or inf/nan
		if (exponent_and_mantissa > 0x7f800000) {
			return (tfxU16)(sign | 0x7e00);	//nan, quieted
		}
		return (tfxU16)(sign | 0x7c00);		//infinity
	}

	if (exponent_and_mantissa < 0x38800000) {
		//Subnormal in half precision, or small enough to flush to zero
		if (exponent_and_mantissa < 0x33000000) {
			return (tfxU16)sign;
		}
		tfxU32 shift = 126 - exponent;
		tfxU32 full_mantissa = (exponent_and_mantissa & 0x7fffff) | 0x800000;
		tfxU32 half_mantissa = full_mantissa >> shift;
		tfxU32 remainder = full_mantissa & ((1u << shift) - 1);
		tfxU32 halfway = 1u << (shift - 1);
		if (remainder > halfway || (remainder == halfway && (half_mantissa & 1))) {
			half_mantissa++;
		}
		return (tfxU16)(sign | half_mantissa);
	}

	//Normal range. Rebias the exponent from 127 to 15 (a subtraction of 112 << 23) and round the mantissa
	//from 23 bits down to 10.
	tfxU32 rebiased = exponent_and_mantissa + 0xc8000000;
	tfxU32 rounded = rebiased + 0x0fff + ((rebiased >> 13) & 1);
	return (tfxU16)(sign | (rounded >> 13));
}


tfxINTERNAL inline __m128i tfx__cvtps_ph_scalar(__m128 floats) {
	float unpacked[4];
	tfxU16 halves[8] = { 0 };
	_mm_storeu_ps(unpacked, floats);
	for (tfxU32 index = 0; index != 4; ++index) {
		halves[index] = tfx__float_to_half_scalar(unpacked[index]);
	}
	return _mm_loadu_si128((const __m128i *)halves);
}

//Convert the low 4 halfs to floats without F16C: shift the half exponent and mantissa into float
//position and rebias the exponent by multiplying with 2^112. The multiply is exact for every finite
//half including subnormals, so this matches _mm_cvtph_ps bit for bit; inf/nan then get the float
//exponent forced to all ones, which also preserves nan payloads.
tfxINTERNAL inline __m128 tfx__cvtph_ps_soft(__m128i halves) {
	const __m128 exponent_rebias = _mm_castsi128_ps(_mm_set1_epi32(0x77800000));	//2^112
	__m128i half_bits = _mm_unpacklo_epi16(halves, _mm_setzero_si128());
	__m128i sign_bits = _mm_slli_epi32(_mm_srli_epi32(half_bits, 15), 31);
	__m128i exponent_and_mantissa = _mm_and_si128(half_bits, _mm_set1_epi32(0x7fff));
	__m128 magnitude = _mm_mul_ps(_mm_castsi128_ps(_mm_slli_epi32(exponent_and_mantissa, 13)), exponent_rebias);
	__m128i infinity_or_nan = _mm_cmpgt_epi32(exponent_and_mantissa, _mm_set1_epi32(0x7bff));
	__m128i magnitude_bits = _mm_or_si128(_mm_castps_si128(magnitude), _mm_and_si128(infinity_or_nan, _mm_set1_epi32(0x7f800000)));
	return _mm_castsi128_ps(_mm_or_si128(magnitude_bits, sign_bits));
}

#ifdef tfxUSEAVX
tfxINTERNAL inline __m128i tfx__cvtps_ph256_scalar(__m256 floats) {
	float unpacked[8];
	tfxU16 halves[8];
	_mm256_storeu_ps(unpacked, floats);
	for (tfxU32 index = 0; index != 8; ++index) {
		halves[index] = tfx__float_to_half_scalar(unpacked[index]);
	}
	return _mm_loadu_si128((const __m128i *)halves);
}

tfxINTERNAL inline __m256 tfx__cvtph_ps256_soft(__m128i halves) {
	__m128 low_floats = tfx__cvtph_ps_soft(halves);
	__m128 high_floats = tfx__cvtph_ps_soft(_mm_srli_si128(halves, 8));
	return _mm256_set_m128(high_floats, low_floats);
}
#endif
#endif

//Define tfxUSEAVX if you want to compile and use AVX simd operations for updating particles, otherwise SSE will be
//used by default
//Note that avx is currently only slightly faster than SSE, probably because memory bandwidth/caching becomes more of an issue at that point. But also I could be doing it wrong!
#ifdef tfxUSEAVX
#define tfxDataWidth 8    
typedef __m256 tfxWideFloat;
typedef __m256i tfxWideInt;
typedef __m256i tfxWideIntLoader;
#define tfxWideLoad _mm256_load_ps
#define tfxWideLoadi _mm256_load_si256
#define tfx128Set _mm_set_ps
#define tfx128Seti _mm_set_epi32
#define tfxWideLoadHalfs(mem_address) _mm_load_si128((tfx128i*)mem_address)
#define tfxWideStoreHalfs _mm_store_si128
#define tfx128SetSingle _mm_set_ps1
#define tfx128SetSinglei _mm_set1_epi32
#define tfx128Load64bytes _mm_loadl_epi64 
#define tfx128UnpackLo8 _mm_unpacklo_epi8
#define tfx128UnpackLo16 _mm_unpacklo_epi16
#define tfx128UnpackHi16 _mm_unpackhi_epi16
#define tfx128SetZeroi _mm_setzero_si128()
#define tfx128Packus32 _mm_packus_epi32
#define tfx128Packus16 _mm_packus_epi16
#define tfx128Convert32 _mm_cvtsi128_si32
#define tfxWideSet _mm256_set_ps
#define tfxWideSetSingle _mm256_set1_ps
#define tfxWideSeti _mm256_set_epi32
#define tfxWideSetSinglei _mm256_set1_epi32
#define tfxWideSet128i _mm256_set_m128i
#define tfxWideExtract128i _mm256_extractf128_si256
#define tfxWideBlend _mm256_blend_ps
#define tfxWideBlendv _mm256_blendv_ps
#define tfxWideAdd _mm256_add_ps
#define tfxWideSub _mm256_sub_ps
#define tfxWideMul _mm256_mul_ps
#define tfxWideDiv _mm256_div_ps
#ifdef tfxUSEFMA
#define tfxWideMulAdd(a, b, c) _mm256_fmadd_ps(a, b, c)
#define tfxWideMulSub(a, b, c) _mm256_fmsub_ps(a, b, c)
#else
#define tfxWideMulAdd(a, b, c) tfxWideAdd(tfxWideMul(a, b), c)
#define tfxWideMulSub(a, b, c) tfxWideSub(tfxWideMul(a, b), c)
#endif
#define tfxWideAddi _mm256_add_epi32
#define tfxWideSubi _mm256_sub_epi32
#define tfxWideMuli _mm256_mullo_epi32
#define tfxWideSqrt _mm256_sqrt_ps
#define tfxWideRSqrt _mm256_rsqrt_ps
#define tfxWideMoveMaski _mm256_movemask_epi8
#define tfxWideMoveMask _mm256_movemask_ps
#define tfxWideShiftRight _mm256_srli_epi32
#define tfxWideShiftLeft _mm256_slli_epi32
#define tfxWideGreaterEqual(v1, v2) _mm256_cmp_ps(v1, v2, _CMP_GE_OS)
#define tfxWideGreater(v1, v2) _mm256_cmp_ps(v1, v2, _CMP_GT_OS)
#define tfxWideGreateri _mm256_cmpgt_epi32
#define tfxWideLess(v1, v2) _mm256_cmp_ps(v1, v2, _CMP_LT_OS)
#define tfxWideLessi(v1, v2) _mm256_cmpgt_epi32(v2, v1)
#define tfxWideLessEqual(v1, v2) _mm256_cmp_ps(v1, v2, _CMP_LE_OS)
#define tfxWideEquals(v1, v2) _mm256_cmp_ps(v1, v2, _CMP_EQ_OS)
#define tfxWideEqualsi _mm256_cmpeq_epi32 
#define tfxWideStore _mm256_store_ps
#define tfxWideStorei _mm256_store_si256
#define tfxWideCasti _mm256_castps_si256
#define tfxWideCast _mm256_castsi256_ps 
#define tfxWideConverti _mm256_cvttps_epi32 
#define tfxWideConvert _mm256_cvtepi32_ps 
#ifdef tfxF16C
#define tfxWideConvertHalfsToFloats _mm256_cvtph_ps
#define tfxWideConvertFloatsToHalfs(floats) _mm256_cvtps_ph(floats, _MM_FROUND_TO_NEAREST_INT)
#else
#define tfxWideConvertHalfsToFloats tfx__cvtph_ps256_soft
#define tfxWideConvertFloatsToHalfs(floats) tfx__cvtps_ph256_scalar(floats)
#endif
#define tfxWideMin _mm256_min_ps
#define tfxWideMax _mm256_max_ps
#define tfxWideMini _mm256_min_epi32
#define tfxWideMaxi _mm256_max_epi32
#define tfxWideOr _mm256_or_ps
#define tfxWideOri _mm256_or_si256
#define tfxWideXOri _mm256_xor_si256
#define tfxWideXOr _mm256_xor_ps
#define tfxWideAnd _mm256_and_ps
#define tfxWideAndi _mm256_and_si256
#define tfxWideAndNot _mm256_andnot_ps
#define tfxWideAndNoti _mm256_andnot_si256
#define tfxWideSetZero _mm256_setzero_ps()
#define tfxWideSetZeroi _mm256_setzero_si256()
#define tfxWideEqualsi _mm256_cmpeq_epi32 
#define tfxWideFloor _mm256_floor_ps
#define tfxWideLookupSet(lookup, index) tfxWideSet(lookup[index.a[7]], lookup[index.a[6]], lookup[index.a[5]], lookup[index.a[4]], lookup[index.a[3]], lookup[index.a[2]], lookup[index.a[1]], lookup[index.a[0]] )
#define tfxWideLookupSetOffset(lookup, index, offset) tfxWideSet(lookup[index.a[7] + offset], lookup[index.a[6] + offset], lookup[index.a[5] + offset], lookup[index.a[4] + offset], lookup[index.a[3] + offset], lookup[index.a[2] + offset], lookup[index.a[1] + offset], lookup[index.a[0] + offset] )

#define tfxWideSetConst(value) {{value, value, value, value, value, value, value, value}}

typedef union {
	int a[8];
	__m256i m;
} tfxWideArrayi;

typedef union {
	float a[8];
	__m256 m;
} tfxWideArray;

const tfxWideArrayi tfxBASEINDEX = { { 0, 1, 2, 3, 4, 5, 6, 7 } };

#else

#define tfxDataWidth 4

#ifdef tfxX86
//Intel Intrinsics
typedef __m128 tfxWideFloat;
typedef __m128i tfxWideInt;
typedef __m128i tfxWideIntLoader;
#define tfxWideLoad _mm_load_ps
#define tfxWideLoadi _mm_load_si128
#define tfxWideSet _mm_set_ps
#define tfxWideSetSingle _mm_set_ps1
#define tfx128Load _mm_load_ps
#define tfx128Set _mm_set_ps
#define tfx128Seti _mm_set_epi32
#define tfx128SetSingle _mm_set_ps1
#define tfx128SetSinglei _mm_set1_epi32
#define tfxWideSeti _mm_set_epi32
#define tfxWideSetSinglei _mm_set1_epi32
#define tfxWideBlend _mm_blend_ps
#define tfxWideBlendv(a, b, mask) _mm_blendv_ps(a, b, mask)
#define tfxWideAdd _mm_add_ps
#define tfxWideSub _mm_sub_ps
#define tfxWideMul _mm_mul_ps
#define tfxWideDiv _mm_div_ps
#ifdef tfxUSEFMA
#define tfxWideMulAdd(a, b, c) _mm_fmadd_ps(a, b, c)
#define tfxWideMulSub(a, b, c) _mm_fmsub_ps(a, b, c)
#else
#define tfxWideMulAdd(a, b, c) tfxWideAdd(tfxWideMul(a, b), c)
#define tfxWideMulSub(a, b, c) tfxWideSub(tfxWideMul(a, b), c)
#endif
//4 halfs are only 8 bytes, and a tfxDataWidth block of a tfxU16 array is only 8 byte aligned, so this
//must be a 64 bit load - a full 16 byte aligned load would fault on every other block
#define tfxWideLoadHalfs(mem_address) _mm_loadl_epi64((const tfx128i*)mem_address)
#define tfxWideStoreHalfs _mm_storel_epi64
#ifdef tfxF16C
#define tfxWideConvertHalfsToFloats _mm_cvtph_ps
#define tfxWideConvertFloatsToHalfs(floats) _mm_cvtps_ph(floats, _MM_FROUND_TO_NEAREST_INT)
#else
#define tfxWideConvertHalfsToFloats tfx__cvtph_ps_soft
#define tfxWideConvertFloatsToHalfs(floats) tfx__cvtps_ph_scalar(floats)
#endif
#define tfxWideAddi _mm_add_epi32
#define tfxWideSubi _mm_sub_epi32
#define tfxWideMuli _mm_mullo_epi32
#define tfxWideSqrt _mm_sqrt_ps
#define tfxWideRSqrt _mm_rsqrt_ps
#define tfxWideMoveMaski _mm_movemask_epi8
#define tfxWideMoveMask _mm_movemask_ps
#define tfxWideShiftRight _mm_srli_epi32
#define tfxWideShiftLeft _mm_slli_epi32
#define tfxWideGreaterEqual(v1, v2) _mm_cmpge_ps(v1, v2)
#define tfxWideGreater(v1, v2) _mm_cmpgt_ps(v1, v2)
#define tfxWideGreateri(v1, v2) _mm_cmpgt_epi32(v1, v2)
#define tfxWideLessEqual(v1, v2) _mm_cmple_ps(v1, v2)
#define tfxWideLess(v1, v2) _mm_cmplt_ps(v1, v2)
#define tfxWideLessi(v1, v2) _mm_cmplt_epi32(v1, v2)
#define tfxWideStore _mm_store_ps
#define tfxWideStorei _mm_store_si128
#define tfxWideCasti _mm_castps_si128 
#define tfxWideCast _mm_castsi128_ps
#define tfxWideConverti _mm_cvttps_epi32 
#define tfxWideConvert _mm_cvtepi32_ps 
#define tfxWideMin _mm_min_ps
#define tfxWideMax _mm_max_ps
#define tfxWideMini _mm_min_epi32
#define tfxWideMaxi _mm_max_epi32
#define tfxWideOr _mm_or_ps
#define tfxWideXOr _mm_xor_ps
#define tfxWideOri _mm_or_si128
#define tfxWideXOri _mm_xor_si128
#define tfxWideAnd _mm_and_ps
#define tfxWideAndNot _mm_andnot_ps
#define tfxWideAndi _mm_and_si128
#define tfxWideAndNoti _mm_andnot_si128
#define tfxWideSetZeroi _mm_setzero_si128()
#define tfxWideSetZero _mm_setzero_ps()
#define tfxWideEqualsi _mm_cmpeq_epi32
#define tfxWideEquals _mm_cmpeq_ps
#define tfxWideShufflei _mm_shuffle_epi32
#ifdef SSE41
#define tfxWideFloor _mm_floor_ps
#else
#define tfxWideFloor tfxFloor128
#endif

#define tfxWideSetConst(value) {{value, value, value, value}}

typedef union {
	int a[4];
	__m128i m;
} tfxWideArrayi;

typedef union {
	float a[4];
	__m128 m;
} tfxWideArray;

#elif defined(tfxARM)
//Arm Intrinsics
typedef float32x4_t tfxWideFloat;
typedef int32x4_t tfxWideInt;
typedef int32_t tfxWideIntLoader;
#define tfxWideLoad vld1q_f32
#define tfxWideLoadi vld1q_s32
inline __attribute__((always_inline)) float32x4_t tfx__128_SET(float e3, float e2, float e1, float e0) {
	float32x4_t r;
	float data[4] __attribute__((aligned(16))) = { e0, e1, e2, e3 };
	r = vld1q_f32(data);
	return r;
}
inline __attribute__((always_inline)) int32x4_t tfx__128i_SET(int e3, int e2, int e1, int e0) {
	int32x4_t r;
	int data[4] __attribute__((aligned(16))) = { e0, e1, e2, e3 };
	r = vld1q_s32(data);
	return r;
}
#define tfx128Load vld1q_f32
#define tfx128Set tfx__128_SET
#define tfx128Seti tfx__128i_SET
#define tfx128SetSingle vdupq_n_f32
#define tfx128SetSinglei vdupq_n_s32
#define tfxWideSet vld1q_f32
#define tfxWideSetSingle vdupq_n_f32
#define tfxWideSeti vld1q_s32
#define tfxWideSetSinglei vdupq_n_s32
#define tfxWideBlendv(a, b, mask) vbslq_f32(vreinterpretq_u32_f32(mask), b, a)
#define tfxWideAdd vaddq_f32
#define tfxWideSub vsubq_f32
#define tfxWideMul vmulq_f32
#define tfxWideDiv vdivq_f32
#define tfxWideMulAdd(a, b, c) vfmaq_f32(c, a, b)
#define tfxWideMulSub(a, b, c) vsubq_f32(vmulq_f32(a, b), c)
#define tfxWideFloor vrndmq_f32
#define tfxWideAddi vaddq_s32
#define tfxWideSubi vsubq_s32
#define tfxWideMuli vmulq_s32
#define tfxWideRSqrt vrsqrteq_f32 // for reciprocal square root approximation
#define tfxWideShiftRight vshrq_n_u32
#define tfxWideShiftLeft vshlq_n_u32
#define tfxWideGreaterEqual(a, b) vreinterpretq_f32_u32(vcgeq_f32(a, b))
#define tfxWideGreater(a, b) vreinterpretq_s32_u32(vcgtq_f32(a,b))
#define tfxWideGreateri vcgtq_s32
#define tfxWideLessEqual(a, b) vreinterpretq_f32_u32(vcleq_f32(a, b))
#define tfxWideLess(a, b) vreinterpretq_f32_u32(vcltq_f32(a, b))
#define tfxWideLessi vcltq_s32
#define tfxWideStore vst1q_f32
#define tfxWideStorei vst1q_s32
#define tfxWideCasti vreinterpretq_s32_f32
#define tfxWideCast vreinterpretq_f32_s32
#define tfxWideConverti vcvtq_s32_f32
#define tfxWideConvert vcvtq_f32_s32
#define tfxWideMin vminq_f32
#define tfxWideMax vmaxq_f32
#define tfxWideMini vminq_s32
#define tfxWideMaxi vmaxq_s32
#define tfxWideOr(a, b) vreinterpretq_f32_s32(vorrq_s32(vreinterpretq_s32_f32(a), vreinterpretq_s32_f32(b)))
#define tfxWideXOr(a, b) vreinterpretq_f32_s32(veorq_s32(vreinterpretq_s32_f32(a), vreinterpretq_s32_f32(b)))
#define tfxWideOri vorrq_s32
#define tfxWideXOri veorq_s32
#define tfxWideAnd(a, b) vreinterpretq_f32_s32(vandq_s32(vreinterpretq_s32_f32(a), vreinterpretq_s32_f32(b)))
#define tfxWideAndi vandq_s32
#define tfxWideAndNoti vbicq_s32
//#define tfxWideAndNot(a, b) vreinterpretq_f32_s32(vandq_s32(vmvnq_s32(vreinterpretq_s32_f32(a)), vreinterpretq_s32_f32(b)))
#define tfxWideAndNot(a, b) vreinterpretq_f32_s32(vbicq_s32(vreinterpretq_s32_f32(b), vreinterpretq_s32_f32(a)))
#define tfxWideSetZeroi vdupq_n_s32(0)
#define tfxWideSetZero vdupq_n_f32(0.0f)
#define tfxWideEqualsi vceqq_s32
#define tfxWideEquals(a, b) vreinterpretq_f32_u32(vceqq_f32(a, b))
static inline int tfx__neon_movemask_ps(float32x4_t v) {
	uint32x4_t s = vshrq_n_u32(vreinterpretq_u32_f32(v), 31);
	return (int)(vgetq_lane_u32(s, 0) | (vgetq_lane_u32(s, 1) << 1) | (vgetq_lane_u32(s, 2) << 2) | (vgetq_lane_u32(s, 3) << 3));
}
#define tfxWideMoveMask tfx__neon_movemask_ps

#define tfxSIMD_AND(a,b) vreinterpretq_f32_s32(vandq_s32(vreinterpretq_s32_f32(a),vreinterpretq_s32_f32(b)))
#define tfxSIMD_AND_NOT(a,b) vreinterpretq_f32_s32(vandq_s32(vmvnq_s32(vreinterpretq_s32_f32(a)),vreinterpretq_s32_f32(b)))
#define tfxSIMD_XOR(a,b) vreinterpretq_f32_s32(veorq_s32(vreinterpretq_s32_f32(a),vreinterpretq_s32_f32(b)))

#define tfxWideSetConst(value) {{value, value, value, value}}

typedef union {
	int a[4];
	int32x4_t m;
} tfxWideArrayi;

typedef union {
	float a[4];
	float32x4_t m;
} tfxWideArray;

#endif

#define tfxWideLookupSet(lookup, index) tfx128Set( lookup[index.a[3]], lookup[index.a[2]], lookup[index.a[1]], lookup[index.a[0]] )
#define tfxWideLookupSetOffset(lookup, index, offset) tfx128Set( lookup[index.a[3] + offset], lookup[index.a[2] + offset], lookup[index.a[1] + offset], lookup[index.a[0] + offset] )

const tfxWideArrayi tfxBASEINDEX = { { 0, 1, 2, 3 } };

#endif

//Memory read or written with tfxWideLoad and tfxWideStore must be aligned to this: 32 bytes under tfxUSEAVX, 16 otherwise
#define tfxWIDE_ALIGNMENT ((tfxU32)alignof(tfxWideFloat))

const tfxWideArrayi tfxWIDEONEi       = tfxWideSetConst(1);
const tfxWideArray tfxWIDEMINUSONE    = tfxWideSetConst(-1.f);
const tfxWideArrayi tfxWIDEMINUSONEi  = tfxWideSetConst(-1);
const tfxWideArray tfxWIDEONE         = tfxWideSetConst(1.f);
const tfxWideArray tfxWIDETWO         = tfxWideSetConst(2.f);
const tfxWideArray tfxWIDEMINUSTWO    = tfxWideSetConst(-2.f);
const tfxWideArray tfxWIDETHREE       = tfxWideSetConst(3.f);
const tfxWideArray tfxWIDEFOUR        = tfxWideSetConst(4.f);
const tfxWideArray tfxWIDEEIGHT       = tfxWideSetConst(8.f);
const tfxWideArray tfxWIDESIXTEEN     = tfxWideSetConst(16.f);
const tfxWideArray tfxWIDEHALF        = tfxWideSetConst(0.5f);
const tfxWideArray tfxWIDE255         = tfxWideSetConst(255.f);
const tfxWideArray tfxWIDE255r         = tfxWideSetConst(1.f / 255.f);
const tfxWideArray tfxWIDEZERO        = tfxWideSetConst(0.f);
const tfxWideArray tfxWIDETHIRTYTWO   = tfxWideSetConst(32.f);
const tfxWideArray tfxMAXUINTf        = tfxWideSetConst((float)UINT32_MAX);
const tfxWideArray tfxSIGNMASK        = tfxWideSetConst(-0.f);
//const tfxWideArray tfxABSMASK		  = tfxWideSetConst(-NAN);
const tfxWideArrayi tfxABSMASKi		  = tfxWideSetConst(0x7FFFFFFF);
const tfxWideArray tfxWIDEPI          = tfxWideSetConst(3.14159265359f);
const tfxWideArray tfxWIDEHALFPI      = tfxWideSetConst(1.570796f);
const tfxWideArray tfxWIDEPI2         = tfxWideSetConst(6.283185307f);
const tfxWideArray tfxWIDEINVTWOPI    = tfxWideSetConst(0.1591549f);
const tfxWideArray tfxWIDETHREEHALFPI = tfxWideSetConst(4.7123889f);
const tfxWideArray tfxWIDEQUARTERPI   = tfxWideSetConst(0.7853982f);
const tfxWideArray tfxWIDEEPS		  = tfxWideSetConst(0.0001f);
const tfxWideArray tfxWIDEEPS2		  = tfxWideSetConst(0.0002f);
const tfxWideArray tfxWIDEEPSILON     = tfxWideSetConst(1e-12f);
const tfxWideArray tfxWIDEEPSILON8    = tfxWideSetConst(1e-8f);
const tfxWideArray tfxWIDENOISEOFFSET = tfxWideSetConst(100.f);

typedef struct tfx_rgba16f_s {
	union {
		struct {
			tfxU16 r;
			tfxU16 g;
			tfxU16 b;
			tfxU16 a;
		};
		tfxU64 packed;
	};
} tfx_rgba16f_t;

#ifdef tfxX86
typedef __m128 tfx128;
typedef __m128i tfx128i;

typedef union {
	int a[4];
	__m128i m;
} tfx128iArray;

typedef union {
	tfxU64 a[2];
	__m128i m;
} tfx128iArray64;

typedef union {
	float a[4];
	__m128 m;
} tfx128Array;

//simd floor function thanks to Stephanie Rancourt: http://dss.stephanierct.com/DevBlog/?p=8
tfxINTERNAL inline tfx128 tfxFloor128(const tfx128 x) {
	//__m128i v0 = _mm_setzero_si128();
	//__m128i v1 = _mm_cmpeq_epi32(v0, v0);
	//__m128i ji = _mm_srli_epi32(v1, 25);
	//__m128 j = *(__m128*)&_mm_slli_epi32(ji, 23); //create vector 1.0f
	//Worth noting that we only need to floor small numbers for the noise algorithm so can get away with this function.
	__m128 j = _mm_set1_ps(1.f); //create vector 1.0f I think this is faster now on more modern CPUs
	__m128i i = _mm_cvttps_epi32(x);
	__m128 fi = _mm_cvtepi32_ps(i);
	__m128 igx = _mm_cmpgt_ps(fi, x);
	j = _mm_and_ps(igx, j);
	return _mm_sub_ps(fi, j);
}

tfxINTERNAL inline tfx_rgba16f_t tfxFloatToHalf128(const tfx128 floats) {
#ifdef tfxF16C
	__m128i half = _mm_cvtps_ph(floats, _MM_FROUND_TO_NEAREST_INT);
#else
	__m128i half = tfx__cvtps_ph_scalar(floats);
#endif
	tfx_rgba16f_t result;
	_mm_storel_epi64((__m128i *)&result, half);
	return result;
}

tfxINTERNAL inline tfx128 tfxHalfToFloat128(const tfx_rgba16f_t half) {
	__m128i packed = _mm_loadl_epi64((const __m128i *)&half);
#ifdef tfxF16C
	return _mm_cvtph_ps(packed);
#else
	return tfx__cvtph_ps_soft(packed);
#endif
}

#elif defined(tfxARM)

typedef float32x4_t tfx128;
typedef int32x4_t tfx128i;

typedef union {
	int a[4];
	tfx128i m;
} tfx128iArray;

typedef union {
	tfxU64 a[2];
	tfx128i m;
} tfx128iArray64;

typedef union {
	float a[4];
	tfx128 m;
} tfx128Array;

#define tfxFloor128 vrndmq_f32

tfxINTERNAL inline tfx_rgba16f_t tfxFloatToHalf128(const tfx128 floats) {
	float16x4_t half = vcvt_f16_f32(floats);
	tfx_rgba16f_t result;
	result.packed = vget_lane_u64(vreinterpret_u64_f16(half), 0);
	return result;
}

tfxINTERNAL inline tfx128 tfxHalfToFloat128(const tfx_rgba16f_t half) {
	uint64x1_t packed = vcreate_u64(half.packed);
	float16x4_t halves = vreinterpret_f16_u64(packed);
	return vcvt_f32_f16(halves);
}

#endif


/*
Copyright (c) 2013, Robin Lobel
All rights reserved. https://github.com/divideconcept/FastTrigo

I just extracted the necessary functions that I need from the above code base and modified to use tfx SIMD_DEFINES
Also fixed a bug in atan2 function where x <= y
*/

tfxINTERNAL inline tfxWideFloat tfxWideFastSqrt(tfxWideFloat squared)
{
#ifdef __wasm__
	//WASM SIMD128 has native f32x4.sqrt but emulates _mm_rsqrt_ps as 1 / sqrt
	return tfxWideSqrt(squared);
#else
	//    static int csr = 0;
	//#if defined(tfxX86)
		//if (!csr) csr = _mm_getcsr() | 0x8040; //DAZ,FTZ (divide by zero=0)
		//_mm_setcsr(csr);
	//#endif
	return tfxWideMul(tfxWideRSqrt(squared), squared);
#endif
}

/*
possible arm function for andnot
float32x4_t andnot_ps(float32x4_t a, float32x4_t b) {
	uint32x4_t not_b = vreinterpretq_u32_f32(vmvnq_f32(b)); // Bitwise NOT of b
	return vreinterpretq_f32_u32(vandq_u32(vreinterpretq_u32_f32(a), not_b)); // Bitwise AND of a and NOT(b)
}
*/

tfxINTERNAL inline tfxWideFloat tfxWideAtan(tfxWideFloat x)
{
	//                                      tfxQUARTERPI*x
	//                                      - x*(fabs(x) - 1)
	//                                      *(0.2447f+0.0663f*fabs(x));
	const tfxWideFloat a = tfxWideSetSingle(0.2447f);
	const tfxWideFloat b = tfxWideSetSingle(0.0663f);
	return tfxWideSub(tfxWideMul(tfxWIDEQUARTERPI.m, x),
		tfxWideMul(tfxWideMul(x, tfxWideSub(tfxWideAndNot(tfxSIGNMASK.m, x), tfxWIDEONE.m)),
			(tfxWideAdd(a, tfxWideMul(b, tfxWideAndNot(tfxSIGNMASK.m, x))))));
}

/*
float atan2(float y, float x)
{
	if (fabs(x) > fabs(y)) {
		float atan = atanf(y / x);
		if (x > 0.f)
			return atan;
		else
			return y > 0.f ? atan + pi : atan - pi;
	}
	else {
		float atan = atanf(x / y);
		return y > 0.f ? halfpi - atan : (-halfpi) - atan;
	}
}
*/

tfxINTERNAL inline tfxWideFloat tfxWideAtan2(tfxWideFloat y, tfxWideFloat x)
{
	tfxWideFloat absxgreaterthanabsy = tfxWideGreater(tfxWideAndNot(tfxSIGNMASK.m, x), tfxWideAndNot(tfxSIGNMASK.m, y));
	tfxWideFloat ratio = tfxWideDiv(tfxWideAdd(tfxWideAnd(absxgreaterthanabsy, y), tfxWideAndNot(absxgreaterthanabsy, x)),
		tfxWideAdd(tfxWideAnd(absxgreaterthanabsy, x), tfxWideAndNot(absxgreaterthanabsy, y)));
	tfxWideFloat atan = tfxWideAtan(ratio);

	tfxWideFloat xgreaterthan0 = tfxWideGreater(x, tfxWideSetZero);
	tfxWideFloat ygreaterthan0 = tfxWideGreater(y, tfxWideSetZero);

	atan = tfxWideXOr(atan, tfxWideAndNot(absxgreaterthanabsy, tfxSIGNMASK.m)); //negate atan if absx<=absy & x>0

	tfxWideFloat shift = tfxWIDEPI.m;
	shift = tfxWideSub(shift, tfxWideAndNot(absxgreaterthanabsy, tfxWIDEHALFPI.m)); //substract tfxHALFPI if absx<=absy
	shift = tfxWideXOr(shift, tfxWideAndNot(ygreaterthan0, tfxSIGNMASK.m)); //negate shift if y<=0
	shift = tfxWideAndNot(tfxWideAnd(absxgreaterthanabsy, xgreaterthan0), shift); //null if abs>absy & x>0

	return tfxWideAdd(atan, shift);
}

tfxINTERNAL inline tfxWideFloat tfxWideCos52s(tfxWideFloat x)
{
	const tfxWideFloat c1 = tfxWideSetSingle(0.9999932946f);
	const tfxWideFloat c2 = tfxWideSetSingle(-0.4999124376f);
	const tfxWideFloat c3 = tfxWideSetSingle(0.0414877472f);
	const tfxWideFloat c4 = tfxWideSetSingle(-0.0012712095f);
	tfxWideFloat x2;      // The input argument squared
	x2 = tfxWideMul(x, x);
	//               (c1+           x2*          (c2+           x2*          (c3+           c4*x2)));
	return tfxWideAdd(c1, tfxWideMul(x2, tfxWideAdd(c2, tfxWideMul(x2, tfxWideAdd(c3, tfxWideMul(c4, x2))))));
}

tfxINTERNAL inline tfxWideFloat tfxWideCos(tfxWideFloat angle) {
	//clamp to the range 0..2pi

	//take absolute value
	angle = tfxWideAndNot(tfxSIGNMASK.m, angle);
	//fmod(angle,twopi)
	angle = tfxWideSub(angle, tfxWideMul(tfxWideConvert(tfxWideConverti(tfxWideMul(angle, tfxWIDEINVTWOPI.m))), tfxWIDEPI2.m)); //simplied SSE2 fmod, must always operate on absolute value
	//if SSE4.1 is always available, comment the line above and uncomment the line below
	//angle=tfxWideSub(angle,tfxWideMul(_mm_floor_ps(tfxWideMul(angle,tfxWideSetSingle(tfxINVTWOPI))),tfxWideSetSingle(tfxPI2))); //faster if SSE4.1 is always available

	tfxWideFloat cosangle = angle;
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEHALFPI.m), tfxWideXOr(cosangle, tfxWideSub(tfxWIDEPI.m, angle))));
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEPI.m), tfxSIGNMASK.m));
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDETHREEHALFPI.m), tfxWideXOr(cosangle, tfxWideSub(tfxWIDEPI2.m, angle))));

	tfxWideFloat result = tfxWideCos52s(cosangle);

	result = tfxWideXOr(result, tfxWideAnd(tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEHALFPI.m), tfxWideLess(angle, tfxWIDETHREEHALFPI.m)), tfxSIGNMASK.m));
	return result;
}

tfxINTERNAL inline tfxWideFloat tfxWideSin(tfxWideFloat angle) {
	return tfxWideCos(tfxWideSub(tfxWIDEHALFPI.m, angle));
}

tfxINTERNAL inline void tfxWideSinCos(tfxWideFloat angle, tfxWideFloat *sin, tfxWideFloat *cos) {
	tfxWideFloat anglesign = tfxWideOr(tfxWIDEONE.m, tfxWideAnd(tfxSIGNMASK.m, angle));

	//clamp to the range 0..2pi

	//take absolute value
	angle = tfxWideAndNot(tfxSIGNMASK.m, angle);
	//fmod(angle,twopi)
	angle = tfxWideSub(angle, tfxWideMul(tfxWideConvert(tfxWideConverti(tfxWideMul(angle, tfxWIDEINVTWOPI.m))), tfxWIDEPI2.m)); //simplied SSE2 fmod, must always operate on absolute value
	//if SSE4.1 is always available, comment the line above and uncomment the line below
	//angle=tfxWideSub(angle,tfxWideMul(_mm_floor_ps(tfxWideMul(angle,tfxWideSetSingle(tfxINVTWOPI))),tfxWideSetSingle(tfxPI2))); //faster if SSE4.1 is always available

	tfxWideFloat cosangle = angle;
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEHALFPI.m), tfxWideXOr(cosangle, tfxWideSub(tfxWIDEPI.m, angle))));
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEPI.m), tfxSIGNMASK.m));
	cosangle = tfxWideXOr(cosangle, tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDETHREEHALFPI.m), tfxWideXOr(cosangle, tfxWideSub(tfxWIDEPI2.m, angle))));

	tfxWideFloat result = tfxWideCos52s(cosangle);

	result = tfxWideXOr(result, tfxWideAnd(tfxWideAnd(tfxWideGreaterEqual(angle, tfxWIDEHALFPI.m), tfxWideLess(angle, tfxWIDETHREEHALFPI.m)), tfxSIGNMASK.m));
	*cos = result;

	tfxWideFloat sinmultiplier = tfxWideMul(anglesign, tfxWideOr(tfxWIDEONE.m, tfxWideAnd(tfxWideGreater(angle, tfxWIDEPI.m), tfxSIGNMASK.m)));
	*sin = tfxWideMul(sinmultiplier, tfxWideFastSqrt(tfxWideSub(tfxWideSetSingle(1.f), tfxWideMul(result, result))));
}

/*
End of Robin Lobel code
*/

//simd mod function thanks to Stephanie Rancourt: http://dss.stephanierct.com/DevBlog/?p=8
tfxINTERNAL inline tfxWideFloat tfxWideMod(const tfxWideFloat a, const tfxWideFloat aDiv) {
	tfxWideFloat c = tfxWideDiv(a, aDiv);
	tfxWideInt i = tfxWideConverti(c);
	tfxWideFloat cTrunc = tfxWideConvert(i);
	tfxWideFloat base = tfxWideMul(cTrunc, aDiv);
	tfxWideFloat r = tfxWideSub(a, base);
	return r;
}

//End of SIMD setup

//----------------------------------------------------------
//Section: Enums
//----------------------------------------------------------

//Struct types
typedef enum {
	//Single object handles
	tfx_struct_type_effect_library					                    = 0 << 16,	
	tfx_struct_type_stage						                = 1 << 16,
	tfx_struct_type_stream    											= 2 << 16,
	tfx_struct_type_animation_manager 									= 3 << 16,
	tfx_struct_type_effect_descriptor 									= 4 << 16,
	tfx_struct_type_gpu_shapes 											= 5 << 16,
	tfx_struct_type_package 											= 6 << 16,
	tfx_struct_type_effect_template										= 7 << 16,
} tfx_struct_type;
tfxINTERNAL const char *tfx__struct_type_to_string(tfx_struct_type struct_type);

//tfx_graph_t presets to determine limits and scales of different graphs, mainly used for the editor
typedef enum {
	tfxGlobalPercentPreset,
	tfxGlobalOpacityPreset,
	tfxGlobalPercentPresetSigned,
	tfxAnglePreset,
	tfxArcPreset,
	tfxEmissionRangePreset,
	tfxDimensionsPreset,
	tfxTranslationPreset,
	tfxLifePreset,
	tfxAmountPreset,
	tfxVelocityPreset,
	tfxWeightPreset,
	tfxWeightVariationPreset,
	tfxNoiseResolutionPreset,
	tfxSpinPreset,
	tfxSpinVariationPreset,
	tfxDirectionVariationPreset,
	tfxFrameratePreset,
	tfxVelocityTurbulancePreset,
	tfxColorPreset,
	tfxSpinOvertimePreset,
	tfxVelocityOvertimePreset,
	tfxWeightOvertimePreset,
	tfxFixedRibbonAnglePreset,
	tfxOpacityOvertimePreset,
	tfxPercentOvertime,
	tfxIntensityOvertimePreset,
	tfxGradientMapperOvertimePreset,
	tfxPathDirectionOvertimePreset,
	tfxPathTranslationOvertimePreset,
	tfxUVOvertimePreset,
	tfxPathPositionPreset,
	//Overtime x axis but absolute units on y, for the acceleration graph that replaced base velocity
	//multiplied by an overtime scale. Appended rather than slotted next to the other overtime presets
	//because graphs store their preset by value.
	tfxAccelerationOvertimePreset,
	//Signed 0-1 for the ribbon morph graphs. The bias is signed so either end of the ribbon can lead the morph,
	//and capped at 1 because a steeper tilt concentrates the travel between the two paths into too few segments
	//and the strip stretches straight across the gap instead of blending.
	tfxMorphPreset,
	tfxRibbonNoiseEnvelopePreset,
	tfxRibbonNoiseAmountPreset,
	tfxRibbonNoiseScrollPreset,
	tfxRibbonLagAmountPreset,
	tfxRibbonLagProfilePreset,
	tfxRibbonClipOffsetPreset,
	tfxHueOvertimePreset,
	tfxGlobalHuePreset,
	tfxLODAmountPreset,
	tfxLODSizePreset,
} tfx_graph_preset;


//--------------------------------------------
//--Graph_types
//--------------------------------------------

//All the different types of graphs, split into main type: global, property, base, variation and overtime
typedef enum {
	tfxGlobal_life,
	tfxGlobal_amount,
	tfxGlobal_velocity,
	tfxGlobal_noise,
	tfxGlobal_width,
	tfxGlobal_height,
	tfxGlobal_weight,
	tfxGlobal_roll_spin,
	tfxGlobal_pitch_spin,
	tfxGlobal_yaw_spin,
	tfxGlobal_stretch,
	tfxGlobal_overall_scale,
	tfxGlobal_intensity,
	tfxGlobal_splatter,
	tfxGlobal_emitter_width,
	tfxGlobal_emitter_height,
	tfxGlobal_emitter_depth,
	tfxGlobal_hue,

	tfxProperty_emission_pitch,
	tfxProperty_emission_yaw,
	tfxProperty_emission_range,
	tfxProperty_splatter,
	tfxProperty_emitter_width,        //Also used for linear extrusion for paths as well
	tfxProperty_emitter_height,
	tfxProperty_emitter_depth,
	tfxProperty_extrusion,
	tfxProperty_arc_size,
	tfxProperty_arc_offset,

	tfxBase_life,
	tfxBase_amount,
	tfxBase_velocity,
	tfxBase_width,
	tfxBase_height,
	tfxBase_weight,
	tfxBase_pitch_spin,
	tfxBase_yaw_spin,
	tfxBase_roll_spin,

	tfxVariation_life,
	tfxVariation_amount,
	tfxVariation_velocity,
	tfxVariation_width,
	tfxVariation_height,
	tfxVariation_weight,
	tfxVariation_path_trajectory_scale,
	tfxVariation_pitch_spin,
	tfxVariation_yaw_spin,
	tfxVariation_roll_spin,
	tfxVariation_noise_resolution,
	tfxVariation_motion_randomness,

	tfxOvertime_red,
	tfxOvertime_green,
	tfxOvertime_blue,
	tfxOvertime_blendfactor,
	tfxOvertime_heat_response,
	tfxOvertime_velocity_adjuster,
	tfxOvertime_velocity_falloff,
	//--These compiled graph values are uploaded to the GPU
	tfxOvertime_intensity,
	tfxOvertime_alpha_sharpness,
	tfxOvertime_curved_alpha,
	tfxOvertime_gradient_mapper,
	tfxOvertime_velocity,
	tfxOvertime_width,
	tfxOvertime_height,
	tfxOvertime_overall_ribbon_scale,
	tfxOvertime_weight,
	tfxOvertime_pitch_spin,
	tfxOvertime_yaw_spin,
	tfxOvertime_roll_spin,
	tfxOvertime_stretch,
	tfxOvertime_velocity_turbulance,
	tfxOvertime_noise_resolution,
	tfxOvertime_motion_randomness,
	tfxOvertime_uv_offset_y,
	tfxOvertime_uv_scale_y,
	tfxOvertime_clip_offset,
	tfxOvertime_clip_size,
	tfxOvertime_morph_amount,
	tfxOvertime_noise_amount,
	tfxOvertime_noise_scroll,
	tfxOvertime_lag_amount,
	tfxOvertime_hue,

	tfxOverlength_intensity,
	tfxOverlength_alpha_sharpness,
	tfxOverlength_curved_alpha,
	tfxOverlength_gradient_map,
	tfxOverlength_width,
	tfxOverlength_ribbon_fixed_angle,
	tfxOverlength_morph_bias,
	tfxOverlength_noise_envelope,
	tfxOverlength_lag_profile,
	tfxOverlength_hue,

	tfxFactor_life,
	tfxFactor_size,
	tfxFactor_velocity,
	tfxFactor_intensity,
	//------------------------------------------------------

	tfxTransform_roll,
	tfxTransform_pitch,
	tfxTransform_yaw,
	tfxTransform_translate_x,
	tfxTransform_translate_y,
	tfxTransform_translate_z,

	tfxForce_profile,

	tfxLOD_amount,
	tfxLOD_size,

	tfxEmitterGraphMaxIndex,

	tfxGraphMaxIndex
} tfx_graph_type;

//These are different tiers of effect updates so that when a library is refreshed effects and their emitters
//are either updated in place or restarted. If multiple changes were made then the highest tier is chosen.
typedef enum {
	tfx_change_tier_nosim,          //Patch the live emitter in place, nothing about the simulation changes
	tfx_change_tier_redraw,         //Patch in place, then redraw so a paused preview shows it
	tfx_change_tier_modify,         //Patch in place only
	tfx_change_tier_resim,          //Restart the effect
	tfx_change_tier_resim_on_pause, //Resart the effect if paused or it's a single emitter, otherwise edit in place
	tfx_change_tier_max,            
} tfx_change_tier;

#define tfxEffectGraph(graph, index_name) graph.graphs[tfxEffect_##index_name##_index]
#define tfxTransformGraph(graph, index_name) graph.graphs[tfxTransform_##index_name##_index]

typedef enum {
	tfxTransform_roll_index,
	tfxTransform_pitch_index,
	tfxTransform_yaw_index,
	tfxTransform_translate_x_index,
	tfxTransform_translate_y_index,
	tfxTransform_translate_z_index,
	tfxTransformGraphs_max_index,
} tfx_transform_graph_index;

typedef enum {
	tfxPath_rotation_range_index,
	tfxPath_rotation_pitch_index,
	tfxPath_rotation_yaw_index,
} tfx_path_graph_index;

typedef enum {
	tfxForce_profile_index,
	tfxForceGraphs_max_index
} tfx_force_graph_index;

typedef enum {
	tfxGlobal_start = tfxGlobal_life,
	tfxGlobal_end = tfxGlobal_hue,
	tfxProperty_start = tfxProperty_emission_pitch,
	tfxProperty_end = tfxProperty_arc_offset,
	tfxBase_start = tfxBase_life,
	tfxBase_end = tfxBase_roll_spin,
	tfxVariation_start = tfxVariation_life,
	tfxVariation_end = tfxVariation_motion_randomness,
	tfxOvertime_start = tfxOvertime_red,
	tfxOvertime_end = tfxOvertime_hue,
	tfxOvertime_color_start = tfxOvertime_red,
	tfxOvertime_color_end = tfxOvertime_heat_response,
	tfxOverlength_start = tfxOverlength_intensity,
	tfxOverlength_end = tfxOverlength_hue,
	tfxFactor_start = tfxFactor_life,
	tfxFactor_end = tfxFactor_intensity,
	tfxTransform_start = tfxTransform_roll,
	tfxTransform_end = tfxTransform_translate_z,
	tfxGPU_lookup_start = tfxOvertime_intensity,
	tfxGPU_lookup_end = tfxFactor_intensity,
} tfx_graph_ranges;

typedef enum {
	tfxOscillator_sine,
	tfxOscillator_square,
	tfxOscillator_sawtooth
} tfx_oscillator_type;

//Different ways that particles can be emitted
typedef enum {
	tfxPoint,
	tfxArea,
	tfxLine,
	tfxEllipse,
	tfxCylinder,
	tfxIcosphere,
	tfxPath,
	tfxOtherEmitter,
	tfxSpawnOnRibbon,
	tfxDisc,
	tfxUser,									//Spawns as a Point, then the host places the particles with its spawn hooks
	tfxBitmap,									//Spawns on the texels of a baked spawn map, laid flat over the emitter's width and depth
	tfxEmissionTypeMax,
} tfx_emission_type;

//User spawns exactly like Point, only the host's spawn hooks tell them apart
inline bool tfx__is_point_emission(tfx_emission_type emission_type) {
	return emission_type == tfxPoint || emission_type == tfxUser;
}

//Whether the kernel generates a Run on GPU emitter's spawns, or why the CPU spawns them and uploads rows instead
typedef enum {
	tfxGPUSpawnPath_generated,
	tfxGPUSpawnPath_shape,							//Icosphere, path, other emitter and spawn on ribbon
	tfxGPUSpawnPath_spawn_source,
} tfx_gpu_spawn_path;

typedef enum {
	tfxExtrusionArc,
	tfxExtrusionLinear
} tfx_path_extrusion_type;

//These must not change, values are used in the save file. Append only.
typedef enum {
	tfxNoNoise,
	tfxWhiteNoise,
	tfxSimplexNoise,
	tfxCurlNoise,
	tfxValueNoise,
} tfx_noise_type;

//These must not change, values are used in the save file. Append only.
typedef enum {
	tfxForceWind,
	tfxForceAttract,	//Also used for repel with negative/positive numbers
	tfxForceVortex,
	tfxForceShockwave,
	tfxForceNoise,
} tfx_force_type;

//The space that a force's direction and wave_axis are authored in. Wind is almost always world space:
//the medium does not rotate with the emitter, and two emitters in the same effect must agree about
//where the gust currently is.
//These must not change, values are used in the save file. Append only.
typedef enum {
	tfxForceSpaceWorld,
	tfxForceSpaceEffect,
	tfxForceSpaceEmitter,
} tfx_force_space;

//Determines how for area, line and ellipse emitters the direction that particles should travel when they spawn
//These must not change, values are used in the save file.
typedef enum {
	tfxInwards,
	tfxOutwards,
	tfxBothways,
	tfxSpecified,
	tfxSurface,
	tfxPathGradient,
	tfxMaxEmissionDirection
} tfx_emission_direction;

//For line effects where traverse line is switched on
//These must not change, values are used in the save file.
typedef enum {
	tfxLoop,
	tfxKill,
	tfxLetFree
} tfx_line_traversal_end_behaviour;

//tfx_graph_t data can be looked up in one of 2 ways, either by just using linear/bezier interpolation (slower), or look up the value in a pre-compiled look up table.
typedef enum {
	tfxPrecise,
	tfxFast
} tfx_lookup_mode;

typedef enum {
	tfxCalculateFrames,
	tfxBakeSpriteData,
	tfxLinkUpSprites,
	tfxLinkUpRibbons,
	tfxCompressSpriteFrames,
	tfxCompressRibbonFrames,
	tfxBakingDone
} tfx_record_progress;

//Block designators for loading effects library and other files like animation sprite data
//The values of existing enums below must never change or older files won't load anymore!
typedef enum {
	tfxStartEffect = 0x00FFFF00,
	tfxEndEffect,
	tfxStartEmitter,
	tfxEndEmitter,
	tfxStartGraphs,
	tfxEndGraphs,
	tfxStartShapes,
	tfxEndShapes,
	tfxStartAnimationSettings,
	tfxEndAnimationSettings,
	tfxStartImageData,
	tfxStartEffectData,
	tfxEndOfFile,
	tfxStartFolder,
	tfxEndFolder,
	tfxStartPreviewCameraSettings,
	tfxEndPreviewCameraSettings,
	tfxStartUnused1,
	tfxEndUnused1,
	tfxStartEffectAnimationInfo,
	tfxEndEffectAnimationInfo,
	tfxStartFrameMeta,
	tfxEndFrameMeta,
	tfxStartFrameOffsets,
	tfxEndFrameOffsets,
	tfxStartRibbonEmitter,
	tfxEndRibbonEmitter,
	tfxStartGraphProperties,
	tfxEndGraphProperties,
	tfxStartPathNodes,
	tfxEndPathNodes,
	tfxStartRibbonFrameMeta,
	tfxEndRibbonFrameMeta,
	tfxStartRibbonEmitterCount,
	tfxEndRibbonEmitterCount,
	//The forces block must be written before either force graph block: the graph lists do not exist until the
	//forces that own them have been created.
	tfxStartForces,
	tfxEndForces,
	tfxStartForceGraphs,
	tfxEndForceGraphs,
	tfxStartForceGraphProperties,
	tfxEndForceGraphProperties,
	//Holds the same path_* keys and node block as the primary path. The reader points the emitter's
	//path_attributes at the morph path for the length of the block rather than carrying duplicate keys.
	tfxStartMorphPath,
	tfxEndMorphPath,
	tfxStartBookmarks,
	tfxEndBookmarks,
	tfxStartSpawnMaps,
	tfxEndSpawnMaps,
	tfxStartLayers,
	tfxEndLayers
} tfx_effect_library_stream_context;

// -- [Bit_fields]
typedef tfxU32 tfxParticleEmitterFlags;			//tfx_particle_emitter_flag_bits
typedef tfxU32 tfxRibbonEmitterFlags;			//tfx_ribbon_emitter_flag_bits
typedef tfxU32 tfxSharedEmitterFlags;			//tfx_shared_emitter_flag_bits
typedef tfxU32 tfxColorRampFlags;				//tfx_color_ramp_flag_bits
typedef tfxU32 tfxGraphFlags;			        //tfx_graph_flag_bits
typedef tfxU32 tfxForceFlags;                   //tfx_force_flag_bits
typedef tfxU32 tfxEffectPropertyFlags;          //tfx_effect_property_flag_bits
typedef tfxU32 tfxBookmarkFlags;                //tfx_bookmark_flag_bits
typedef tfxU32 tfxParticleFlags;                //tfx_particle_flag_bits
typedef tfxU32 tfxEmitterStateFlags;            //tfx_emitter_state_flag_bits
typedef tfxU32 tfxRibbonEmitterStateFlags;      //tfx_ribbon_emitter_state_flag_bits
typedef tfxU32 tfxRibbonFlags;		            //tfx_ribbon_flag_bits
typedef tfxU32 tfxRibbonBucketFlags;            //tfx_ribbon_bucket_flag_bits
typedef tfxU32 tfxRibbonBucketComputeShaderType;//tfx_ribbon_compute_shader_type
typedef tfxU32 tfxEffectStateFlags;             //tfx_effect_state_flag_bits
typedef tfxU32 tfxAttributeNodeFlags;           //tfx_attribute_node_flag_bits
typedef tfxU32 tfxAngleSettingFlags;            //tfx_angle_setting_flag_bits
typedef tfxU32 tfxStageFlags;					//tfx_stage_flag_bits
typedef tfxU32 tfxEffectCloningFlags;           //tfx_effect_cloning_flag_bits
typedef tfxU32 tfxAnimationFlags;               //tfx_animation_flag_bits
typedef tfxU32 tfxAnimationInstanceFlags;       //tfx_animation_instance_flag_bits
typedef tfxU32 tfxAnimationManagerFlags;        //tfx_animation_manager_flag_bits
typedef tfxU32 tfxEmitterPathFlags;             //tfx_emitter_path_flag_bits
typedef tfxU32 tfxEmitterControlProfileFlags;   //tfx_emitter_control_profile_flag_bits
typedef tfxU32 tfxContextPolicyFlags;			//tfx_context_policy_flag_bits
typedef tfxU32 tfxPackageFlags;                 //tfx_package_flag_bits
typedef tfxU32 tfxUserSpawnLocationFlags;       //tfx_user_spawn_location_flag_bits
typedef tfxU32 tfxUserSpawnLocationListFlags;   //tfx_user_spawn_location_list_flag_bits
typedef tfxU32 tfxUserSpawnLocationRequestFlags;	//tfx_user_spawn_location_request_flag_bits

typedef enum {
	tfxSharedFlag_capture_after_transform						= 1 << 8,
	tfxSharedFlag_remove										= 1 << 9
} tfx_shared_flag_bits;

typedef enum {
	tfxPackageFlags_none                                        = 0,
	tfxPackageFlags_loaded_from_memory                          = 1
} tfx_package_flag_bits;

typedef enum {
	tfxEffectCloningFlags_none                                  = 0,
	tfxEffectCloningFlags_keep_user_data                        = 1 << 0,
	tfxEffectCloningFlags_clone_graphs                          = 1 << 1,
	tfxEffectCloningFlags_history                               = 1 << 2,
	tfxEffectCloningFlags_clone_camera_settings                 = 1 << 3,
	tfxEffectCloningFlags_share_gpu_data                        = 1 << 4,		//Templates: use the source's ramp rows, GPU property entries and graph lookups until an override changes them
	tfxEffectCloningFlags_camera_and_graphs		                = tfxEffectCloningFlags_clone_graphs | tfxEffectCloningFlags_clone_camera_settings 
} tfx_effect_cloning_flag_bits;

typedef enum {
	tfxBillboarding_align_to_camera                             = 0,            //Align to Camera only
	tfxBillboarding_free_align                                  = 1,            //Free align
	tfxBillboarding_align_to_camera_and_vector                  = 2,            //Align to camera and vector
	tfxBillboarding_align_to_vector                             = 3,            //Align to vector
	tfxBillboarding_max                                         = 4
} tfx_billboarding_option;

//Seconds of travel a stretch of 1 streaks a particle over, whatever the update rate
#define tfxSTRETCH_REFERENCE_TIME (1.f / 60.f)

//Instances and ribbons keep the animation frame in the low 13 bits of their indexes
#define tfxMAX_ANIMATION_FRAMES 8192

//Instance indexes keep the property index in 16 bits, ribbon texture_indexes keep the ramp layer in 8
#define tfxMAX_GLOBAL_PARTICLE_PROPERTIES 65536
#define tfxMAX_GLOBAL_COLOR_RAMP_LAYERS 256

typedef enum {
	tfxEmitterControlProfile_basic                              = 0,
	tfxEmitterControlProfile_simplex_noise                      = 1 << 0,
	tfxEmitterControlProfile_curl_noise                         = 1 << 1,
	tfxEmitterControlProfile_motion_randomness                  = 1 << 2,
	tfxEmitterControlProfile_path                               = 1 << 4,
	tfxEmitterControlProfile_rotated_path						= 1 << 5,
	tfxEmitterControlProfile_edge_traversal                     = 1 << 6,
	tfxEmitterControlProfile_edge_kill                          = 1 << 7,
	tfxEmitterControlProfile_edge_loop                          = 1 << 8,
	tfxEmitterControlProfile_stretch                            = 1 << 9,
	tfxEmitterControlProfile_other_ribbon_emitter_path          = 1 << 10,
	tfxEmitterControlProfile_spin3d                             = 1 << 11,
	tfxEmitterControlProfile_spin                               = 1 << 12,
	tfxEmitterControlProfile_trajectory                         = 1 << 13,
	tfxEmitterControlProfile_line		                        = 1 << 14,
	tfxEmitterControlProfile_rotated_line                       = 1 << 15,
	tfxEmitterControlProfile_value_noise                        = 1 << 16,
	tfxEmitterControlProfile_forces                             = 1 << 17,
	tfxEmitterControlProfile_has_simplex_noise_type				= tfxEmitterControlProfile_simplex_noise | tfxEmitterControlProfile_curl_noise | tfxEmitterControlProfile_value_noise,
	tfxEmitterControlProfile_has_any_noise						= tfxEmitterControlProfile_simplex_noise | tfxEmitterControlProfile_curl_noise | tfxEmitterControlProfile_value_noise | tfxEmitterControlProfile_motion_randomness,
	tfxEmitterControlProfile_has_rotated_path_or_line			= tfxEmitterControlProfile_rotated_path | tfxEmitterControlProfile_trajectory | tfxEmitterControlProfile_rotated_line,
	tfxEmitterControlProfile_any_line							= tfxEmitterControlProfile_line | tfxEmitterControlProfile_rotated_line,
	tfxEmitterControlProfile_drag_is_noop 						= tfxEmitterControlProfile_trajectory,
} tfx_emitter_control_profile_flag_bits;

typedef enum {
	tfx_ctx_policy_flag_none                                	= 0,
	tfx_ctx_policy_flag_velocity_is_bezier_graph            	= 1,
	tfx_ctx_policy_flag_velocity_has_oscillator             	= 1 << 1,
	tfx_ctx_policy_flag_weight_is_bezier_graph              	= 1 << 2,
	tfx_ctx_policy_flag_weight_has_oscillator               	= 1 << 3,
	tfx_ctx_policy_flag_velocity_turbulance_is_bezier_graph 	= 1 << 4,
	tfx_ctx_policy_flag_velocity_turbulance_has_oscillator  	= 1 << 5,
	tfx_ctx_policy_flag_noise_resolution_is_bezier_graph    	= 1 << 6,
	tfx_ctx_policy_flag_noise_resolution_has_oscillator     	= 1 << 7,
	tfx_ctx_policy_flag_motion_randomness_is_bezier_graph   	= 1 << 8,
	tfx_ctx_policy_flag_motion_randomness_has_oscillator    	= 1 << 9,
	tfx_ctx_policy_flag_is_ordered				              	= 1 << 12,
	tfx_ctx_policy_flag_transform_relative						= 1 << 13,
	tfx_ctx_policy_flag_anisotropic_noise                    	= 1 << 16,
	tfx_ctx_policy_flag_forces                               	= 1 << 17,
	tfx_ctx_policy_flag_spawn_impulse_on_loop                	= 1 << 18,
	tfx_ctx_policy_flag_drag_variation                       	= 1 << 19,
	tfx_ctx_policy_flag_has_position_forces                    	= 1 << 20,		//Position dependent forces evaluated where the particle is
	tfx_ctx_policy_flag_location_forces                        	= 1 << 21,		//Position dependent forces evaluated in each particle's spawn location frame
	tfx_ctx_policy_flag_location_noise                         	= 1 << 22,		//A bounded noise field whose falloff is measured in each particle's spawn location frame
	tfx_ctx_policy_flag_location_clock                         	= 1 << 23,		//A per location force or noise timed by each particle's spawn location age: a shockwave, a delay or a fluctuation
	tfx_ctx_policy_flag_global_position_forces                 	= 1 << 24,		//Stage global position forces evaluated in world space
	tfx_ctx_policy_flag_global_forces_relative                 	= 1 << 25,		//Stage global forces evaluated by transforming a relative bank to world space and back
	tfx_ctx_policy_flag_global_relative_wind                   	= 1 << 26,		//Stage global wind evaluated per particle in the relative pass because spawn locations carry rotations
} tfx_context_policy_flag_bits;

typedef enum {
	tfxStageFlags_none                              	= 0,
	tfxStageFlags_updating		                     	= 1,
	tfxStageFlags_disable_spawning                  	= 2,
	tfxStageFlags_gpu_group_order_changed           	= 1 << 3,		//A GPU group was added or released or its sort key changed, so gpu_group_order needs rebuilding
	tfxStageFlags_library_freed                     	= 1 << 4,		//tfx_FreeLibrary removed effects since the last instance write, so the instance buffer still holds them
	tfxStageFlags_library_freed_tip_shown           	= 1 << 5,
	tfxStageFlags_update_base_values                	= 1 << 6,
	tfxStageFlags_dynamic_sprite_allocation         	= 1 << 7,
	tfxStageFlags_animation_loops                   	= 1 << 9,
	tfxStageFlags_single_threaded                   	= 1 << 12,
	tfxStageFlags_double_buffer_sprites             	= 1 << 13,
	tfxStageFlags_recording_sprites                 	= 1 << 14,
	tfxStageFlags_using_uids                        	= 1 << 15,
	tfxStageFlags_auto_order_effects                	= 1 << 19,
	tfxStageFlags_has_ribbons_to_draw               	= 1 << 20,
	tfxStageFlags_spawn_location_tip_shown          	= 1 << 21,
	tfxStageFlags_warming_up		                	= 1 << 23,
	tfxStageFlags_sort_effects_by_key               	= 1 << 24,		//Set the first time an effect is given a non zero sort key
	tfxStageFlags_skip_instance_writes              	= 1 << 25,		//Warmup and intermediate sub steps: simulate the particles without writing instances
	tfxStageFlags_instances_not_written             	= 1 << 26,		//The last tick skipped instance writes, so the instance buffer doesn't match the simulation
	tfxStageFlags_gpu_frame_fetched                 	= 1 << 27,		//tfx_GetGPUParticleFrame has handed the frame out, so the next tick starts a new one
	tfxStageFlags_gpu_simulation_off                	= 1 << 28,		//tfx_SetStageGPUSimulation turned it off, so effects added now run their GPU emitters on the CPU
	tfxStageFlags_no_gpu_pool_tip_shown             	= 1 << 29,
	tfxStageFlags_unfetched_tip_shown               	= 1 << 30,
} tfx_stage_flag_bits;

//These values must stay the same
typedef enum {
	tfxVectorAlignType_motion,
	tfxVectorAlignType_emission,
	tfxVectorAlignType_emitter,
	tfxVectorAlignType_velocity,
	tfxVectorAlignType_max,
} tfx_vector_align_type;

typedef enum {
	tfxPathFlags_none,
	tfxPathFlags_mode_origin                                    = 1 << 1,
	tfxPathFlags_mode_node                                      = 1 << 2,
	tfxPathFlags_reverse_direction                              = 1 << 4,
	tfxPathFlags_rotation_range_yaw_only                        = 1 << 5
} tfx_emitter_path_flag_bits;

//How an angle is picked within its range. Values are serialized so must stay the same.
typedef enum {
	tfxAngleStepDistribution_random,
	tfxAngleStepDistribution_sequential,
	tfxAngleStepDistribution_ping_pong,
	tfxAngleStepDistribution_shuffled,
	tfxAngleStepDistribution_max,
} tfx_angle_step_distribution;

typedef enum {
	tfxAngleStepFlags_none                                      = 0,
	tfxAngleStepFlags_restart_each_spawn                        = 1 << 0,      //Start from the first division on every spawn batch
	tfxAngleStepFlags_ring                                      = 1 << 1,      //Emission only: step around the edge of the emission cone instead of across it
	tfxAngleStepFlags_cap                                       = 1 << 2       //Emission only: spread the divisions evenly over the whole emission cone on a fibonacci spiral
} tfx_angle_step_flag_bits;

typedef enum {
	tfxEmissionStepLayout_fan,
	tfxEmissionStepLayout_ring,
	tfxEmissionStepLayout_cap,
	tfxEmissionStepLayout_max,
} tfx_emission_step_layout;

                                                                                //Particle property that defines how a particle will rotate
typedef enum {
	tfxAngleSettingFlags_none                                   = 0,            //No flag
	tfxAngleSettingFlags_align_roll                             = 1 << 0,       //Align the particle with it's direction of travel in
	tfxAngleSettingFlags_random_roll                            = 1 << 1,       //Chose a random angle at spawn time/state_flags
	tfxAngleSettingFlags_specify_roll                           = 1 << 2,       //Specify the angle at spawn time
	tfxAngleSettingFlags_align_with_emission                    = 1 << 3,       //Align the particle with the emission direction only
	tfxAngleSettingFlags_random_pitch                           = 1 << 4,       //3d mode allows for rotating pitch and yaw when not using billboarding (when particle always faces the camera)
	tfxAngleSettingFlags_random_yaw                             = 1 << 5,
	tfxAngleSettingFlags_specify_pitch                          = 1 << 6,
	tfxAngleSettingFlags_specify_yaw                            = 1 << 7
} tfx_angle_setting_flag_bits;

typedef enum {
	tfxEffectPropertyFlags_none                                 = 0,
	tfxEffectPropertyFlags_depth_draw_order                     = 1 << 1,
	tfxEffectPropertyFlags_guaranteed_order                     = 1 << 2,
	tfxEffectPropertyFlags_age_order                            = 1 << 3,
	tfxEffectPropertyFlags_use_keyframes                        = 1 << 4,
	tfxEffectPropertyFlags_include_in_sprite_data_export        = 1 << 5,		//In the editor you can specify which effects you want to be included in a spritedata export
	tfxEffectPropertyFlags_global_uniform_size                  = 1 << 6,		//Keep the global particle size uniform
	tfxEffectPropertyFlags_is_in_folder                         = 1 << 7,		//This effect is located inside a folder. 
	tfxEffectPropertyFlags_marked_for_deletion                  = 1 << 8,		//Marked for deletion after a library refresh
	tfxEffectPropertyFlags_was_updated 			                = 1 << 9,		//The effect was updated after a library refresh
	tfxEffectPropertyFlags_user_spawn_locations                 = 1 << 10,		//The effect and it's emitters spawns at locations provided by the user
	tfxEffectPropertyFlags_lod                                  = 1 << 11,		//Spawn amounts scale with camera distance, see lod_distances
	tfxEffectPropertyFlags_history_effect					    = 1 << 12,		//Flagged if the effect is just a change in the editor
	tfxEffectPropertyFlags_shares_color_ramp				    = 1 << 13,		//Template emitter: its ramp row and GPU property entry belong to the library emitter it was cloned from
	tfxEffectPropertyFlags_shares_graph_lookups				    = 1 << 14,		//Template emitter: gpu_lookup_offset belongs to the library emitter it was cloned from
	tfxEffectPropertyFlags_is_ordered						    = tfxEffectPropertyFlags_depth_draw_order | tfxEffectPropertyFlags_age_order,
} tfx_effect_property_flag_bits;

typedef enum {
	tfxEmitterPropertyFlags_none							    = 0,
	//First 2 bits reserved for billboarding type
	tfxEmitterPropertyFlags_edge_traversal					    = 1 << 3,       //Line and Path emitters only: make particles traverse the line/path
	tfxEmitterPropertyFlags_base_uniform_size				    = 1 << 4,       //Keep the base particle size uniform
	tfxEmitterPropertyFlags_lifetime_uniform_size			    = 1 << 5,		//Keep the size over lifetime of the particle uniform
	tfxEmitterPropertyFlags_wrap_single_sprite				    = 1 << 6,		//When recording sprite data, single particles can have their invalid capured index set to the current frame for better looping
	tfxEmitterPropertyFlags_use_spawn_ratio					    = 1 << 7,       //Option for area emitters to multiply the amount spawned by a ration of particles per pixels squared
	tfxEmitterPropertyFlags_area_open_ends					    = 1 << 8,       //Only sides of the area/cylinder are spawned on when fill area is not checked
	tfxEmitterPropertyFlags_match_amount_to_grid_points		    = 1 << 9,		//Match the amount to spawn with a single emitter to the number of grid points in the effect
	tfxEmitterPropertyFlags_run_on_gpu						    = 1 << 10,		//Makes this emitter a custom GPU emitter
	tfxEmitterPropertyFlags_alt_velocity_lifetime_sampling	    = 1 << 11,		//The point on the path dictates where on the velocity overtime graph that the particle should sample from rather then the age of the particle
	tfxEmitterPropertyFlags_alt_color_lifetime_sampling		    = 1 << 12,		//The point on the path dictates where on the color overtime graph that the particle should sample from rather then the age of the particle
	tfxEmitterPropertyFlags_alt_size_lifetime_sampling		    = 1 << 13,		//The point on the path dictates where on the size overtime graph that the particle should sample from rather then the age of the particle
	tfxEmitterPropertyFlags_relative_angle					    = 1 << 14,       //Keep the angle of the particles relative to the current angle of the emitter
	tfxEmitterPropertyFlags_use_path_as_trajectory				= 1 << 15,		//When using path emission type, all particles will be spawned at the start of the path only and travel along the path. Only available when traverse edge is active
	tfxEmitterPropertyFlags_orient_to_camera					= 1 << 16,		//Turn the emitter to face the stage camera once when it's created. It does not keep tracking the camera after that
	tfxEmitterPropertyFlags_enable_global_forces				= 1 << 17,		//Emitter is affected by stage global forces (off by default)
} tfx_particle_emitter_flag_bits;

typedef enum {
	tfxSharedEmitterPropertyFlags_none                          = 0,
	tfxSharedEmitterPropertyFlags_random_color					= 1 << 0,       //Pick a random color from the color overtime gradient rather then change the color over the lifetime of the particle
	tfxSharedEmitterPropertyFlags_relative_position				= 1 << 1,       //Keep the particles position relative to the current position of the emitter
	tfxSharedEmitterPropertyFlags_single						= 1 << 2,       //Only spawn a single particle (or number of particles specified by spawn_amount) that does not expire
	tfxSharedEmitterPropertyFlags_spawn_on_grid					= 1 << 3,       //When using an area, line or ellipse emitter, spawn along a grid
	tfxSharedEmitterPropertyFlags_grid_spawn_clockwise			= 1 << 4,	    //Spawn clockwise/left to right around the area
	tfxSharedEmitterPropertyFlags_fill_area						= 1 << 5,       //Fill the area
	tfxSharedEmitterPropertyFlags_emitter_handle_auto_center	= 1 << 6,		//Center the handle of the emitter
	tfxSharedEmitterPropertyFlags_animate						= 1 << 7,       //Animate the particle shape if it has more than one frame of animation
	tfxSharedEmitterPropertyFlags_reverse_animation				= 1 << 8,       //Make the image animation go in reverse
	tfxSharedEmitterPropertyFlags_play_once						= 1 << 9,       //Play the animation once only
	tfxSharedEmitterPropertyFlags_random_start_frame			= 1 << 10,      //Start the animation of the image from a random frame
	tfxSharedEmitterPropertyFlags_grid_spawn_random				= 1 << 12,		//Spawn on grid points but randomly rather then in sequence
	tfxSharedEmitterPropertyFlags_spawn_location_source			= 1 << 13,	    //This emitter is the source for another emitter that uses it to spawn particles at the location of this emitters' particles
	tfxSharedEmitterPropertyFlags_enabled						= 1 << 14,      //The emitter is enabled or not, meaning it will or will not be added the effect manager with tfx__add_effect
	tfxSharedEmitterPropertyFlags_use_color_hint				= 1 << 15,	    //Activate a second color to tint the particles and mix between the two colors.
	tfxSharedEmitterPropertyFlags_is_in_folder					= 1 << 16,
	tfxSharedEmitterPropertyFlags_exclude_from_hue_adjustments	= 1 << 17,		//Emitter will be excluded from effect hue adjustments if this flag is checked
	tfxSharedEmitterPropertyFlags_hidden						= 1 << 18,		//Flagged when hidden from showing in the editor. This is mainly used in the undo/history system.
	tfxSharedEmitterPropertyFlags_do_not_render					= 1 << 19,		//particles will be processed but their scale will be set to 0 so that they're not rendered.
	tfxSharedEmitterPropertyFlags_uniform_distribution			= 1 << 20,		//Place particles with a low discrepancy sequence rather than random sampling so that they spread evenly instead of clumping
} tfx_shared_emitter_flag_bits;

typedef enum {
	tfxRibbonPropertyFlags_none                                 = 0,
	tfxRibbonPropertyFlags_use_path_from_another_emitter	    = 1 << 0,
	tfxRibbonPropertyFlags_static							    = 1 << 1,
	tfxRibbonPropertyFlags_always_face_camera				    = 1 << 2,
	tfxRibbonPropertyFlags_minimal_twist				    = 1 << 3,
	tfxRibbonPropertyFlags_fixed_angle						    = 1 << 4,
	tfxRibbonPropertyFlags_enable_morph    						= 1 << 5,
	tfxRibbonPropertyFlags_enable_noise    						= 1 << 6,
	tfxRibbonPropertyFlags_enable_lag      						= 1 << 7,
	tfxRibbonPropertyFlags_orient_to_surface_normal			    = 1 << 8,
} tfx_ribbon_emitter_flag_bits;

typedef enum {
	tfxColorRampFlags_none                                      = 0,
	tfxColorRampFlags_use_sinusoidal_ramp_generation            = 1 << 0,		//Use this flag to toggle between sinusoidal color ramp generation
} tfx_color_ramp_flag_bits;

typedef enum {
	tfxForceFlags_none                                          = 0,
	tfxForceFlags_enabled                                       = 1 << 0,	//Cleared to mute a force without deleting it. A force list with no enabled entries must not raise the control profile bit
} tfx_force_flag_bits;

typedef enum {
	tfxGraphFlags_none                                          = 0,
	tfxGraphFlags_use_bezier_sampling                           = 1 << 0,	
	tfxGraphFlags_enable_oscillator                             = 1 << 1,	
	tfxGraphFlags_multi_node_graph                              = 1 << 2,	
} tfx_graph_flag_bits;

typedef enum {
	tfxParticleFlags_none                                       = 0,
	tfxParticleFlags_capture_after_transform                    = tfxSharedFlag_capture_after_transform,    //Particle will be captured after a transfrom, used for traversing lines and looping back to the beginning to avoid lerping imbetween
	tfxParticleFlags_remove                                     = tfxSharedFlag_remove						//Particle will be removed this or next frame
} tfx_particle_flag_bits;

typedef enum {
	tfxEmitterStateFlags_none                                   = 0,
	tfxEmitterStateFlags_stop_spawning                          = 1 << 3,       //Tells the emitter to stop spawning
	tfxEmitterStateFlags_remove                                 = 1 << 4,       //Tells the effect/emitter to remove itself from the effect manager immediately
	tfxEmitterStateFlags_no_tween_this_update                   = 1 << 7,       //Internal flag generally, but you could use it if you want to teleport the effect to another location
	tfxEmitterStateFlags_is_single                              = 1 << 8,
	tfxEmitterStateFlags_not_line                               = 1 << 9,
	tfxEmitterStateFlags_can_spin                               = 1 << 12,
	tfxEmitterStateFlags_is_edge_traversal                      = 1 << 13,
	tfxEmitterStateFlags_loop                                   = 1 << 15,
	tfxEmitterStateFlags_kill                                   = 1 << 16,
	tfxEmitterStateFlags_single_shot_done                       = 1 << 17,
	tfxEmitterStateFlags_no_tween                               = 1 << 20,
	tfxEmitterStateFlags_align_with_velocity                    = 1 << 21,
	tfxEmitterStateFlags_can_spin_pitch_and_yaw                 = 1 << 24,      //For 3d emitters that have free alignment and not always facing the camera
	tfxEmitterStateFlags_has_path                               = 1 << 25,
	tfxEmitterStateFlags_orient_to_camera_pending               = 1 << 26,      //The camera facing rotation hasn't been latched yet. Cleared on the emitter's first update once the parent effect has a world transform
	tfxEmitterStateFlags_has_rotated_path                       = 1 << 27,
	tfxEmitterStateFlags_lod_held                               = 1 << 29,      //LoD lowered this update's spawns, so nothing alive isn't a gap to time the effect out on. Ribbon emitters use the same bit
	tfxEmitterStateFlags_relative_angle                         = 1 << 28,      //Relative angle on a billboard mode that doesn't take its orientation from the alignment vector, which already carries the emitter rotation
	tfxEmitterStateFlags_wrap_single_sprite                     = 1 << 30,
	tfxEmitterStateFlags_src_ribbon_is_also_relative	        = 1 << 31,	    //Flagged when emission type is spawn on ribbon and both the emitter and ribbon emitter are relative.
} tfx_emitter_state_flag_bits;

typedef enum {
	tfxRibbonEmitterStateFlags_none                             = 0,
	tfxRibbonEmitterStateFlags_remove                           = 1 << 4,       //Tells the effect/emitter to remove itself from the effect manager immediately
	tfxRibbonEmitterStateFlags_no_tween_this_update             = 1 << 7,       //Same bit as tfxEffectStateFlags_no_tween_this_update so it can be inherited from the effect
	tfxRibbonEmitterStateFlags_single_shot_done                 = 1 << 17,
	tfxRibbonEmitterStateFlags_orient_to_camera_pending         = 1 << 26,      //Same as tfxEmitterStateFlags_orient_to_camera_pending
} tfx_ribbon_emitter_state_flag_bits;

typedef enum {
	tfxRibbonFlags_none		                                    = 0,
	tfxRibbonFlags_active	                                    = 1 << 0,
	tfxRibbonFlags_relative                                     = 1 << 1
} tfx_ribbon_flag_bits;

typedef enum {
	tfxRibbonBucketFlags_none                                   = 0,
	tfxRibbonBucketFlags_initialised                            = 1 << 1,
	tfxRibbonBucketFlags_removed_emitters                       = 1 << 2,       //The bucket update removed ribbon emitters whose slots the update thread frees after the pass
} tfx_ribbon_bucket_flag_bits;

typedef enum {
	tfxRibbonShader_always_face_camera,
	tfxRibbonShader_fixed_angle,
	tfxRibbonShader_minimal_twist,
	tfxRibbonShader_half_pipe,				//Faces the camera with a semicircle cross section that bulges towards it, depth from the lighting roundness
} tfx_ribbon_compute_shader_type;

//Tessellation is packed into 3 bits of each ribbon vertex
#define tfxRIBBON_MAX_TESSELLATION 7
#define tfxRIBBON_DEFAULT_TESSELLATION 3

//Where a lit ribbon's normal points. Radial is 0 so that baked ribbons from before lighting read as the default
typedef enum {
	tfxRibbonNormal_radial,					//Out from the ribbon's origin, for ribbons that wrap around it
	tfxRibbonNormal_surface,				//The ribbon's face, turned towards the camera
	tfxRibbonNormal_max
} tfx_ribbon_normal_mode;

//An emitter's lighting word, [wrap unorm8 << 16 | roundness unorm8 << 8 | tfx_ribbon_normal_mode], which the lit entry points read on a lit layer
#define tfxLIGHTING_NORMAL_SHIFT 0
#define tfxLIGHTING_ROUNDNESS_SHIFT 8
#define tfxLIGHTING_WRAP_SHIFT 16
#define tfxLIGHTING_DEFAULT_BILLBOARD ((128u << tfxLIGHTING_WRAP_SHIFT) | (255u << tfxLIGHTING_ROUNDNESS_SHIFT))
#define tfxLIGHTING_DEFAULT_RIBBON ((128u << tfxLIGHTING_WRAP_SHIFT) | tfxRibbonNormal_radial)
//Only in the GPU ribbon emitter rows, set when the emitter's layer isn't lit so tfx_ribbon_compute skips the normals
#define tfxLIGHTING_UNLIT_LAYER (1u << 7)

tfxINTERNAL inline float tfx__lighting_unorm8(tfxU32 lighting, tfxU32 shift) {
	return (float)((lighting >> shift) & 0xFFu) / 255.f;
}

tfxINTERNAL inline tfxU32 tfx__set_lighting_unorm8(tfxU32 lighting, tfxU32 shift, float value) {
	const float clamped = value < 0.f ? 0.f : (value > 1.f ? 1.f : value);
	return (lighting & ~(0xFFu << shift)) | ((tfxU32)(clamped * 255.f + 0.5f) << shift);
}

typedef enum {
	tfxEffectStateFlags_none                                    = 0,
	tfxEffectStateFlags_remove                                  = 1 << 4,       //Tells the effect/emitter to remove itself from the effect manager immediately
	tfxEffectStateFlags_retain_matrix                           = 1 << 6,       //Internal flag about matrix usage
	tfxEffectStateFlags_no_tween_this_update                    = 1 << 7,       //Internal flag generally, but you could use it if you want to teleport the effect to another location
	tfxEffectStateFlags_override_overall_scale                   = 1 << 8,       //Flagged when the over scale is overridden with tfx_SetEffectOverallScale
	tfxEffectStateFlags_override_orientiation                   = 1 << 9,       //Flagged when any of the effect angles are overridden
	tfxEffectStateFlags_override_width_multiplier               = 1 << 10,      //Set by tfx_SetEffectWidthMultiplier, which replaces the effect's emitter width graph
	tfxEffectStateFlags_override_height_multiplier              = 1 << 14,
	tfxEffectStateFlags_override_depth_multiplier               = 1 << 19,
	tfxEffectStateFlags_warming_up                              = 1 << 11,      //Set on each effect currently being warmed up so shared ribbon-bucket walkers can filter to just the warming subset
	tfxEffectStateFlags_pending_warmup                          = 1 << 12,      //Set when an effect has a queued entry in pm->warmup_effects[0]; used by tfx__add_warmup_effect to coalesce duplicate adds
	tfxEffectStateFlags_user_spawn_locations                    = 1 << 13,      //Point emitters spawn at the locations added with tfx_AddSpawnLocation, other shapes don't spawn
	tfxEffectStateFlags_hold_age                                = 1 << 15,      //Set by tfx__hold_effect_age: the effect and its emitters take their ages from held_age instead of advancing
	tfxEffectStateFlags_override_global_forces                  = 1 << 16,      //Set by tfx_SetEffectEnableGlobalForces, overrides per-emitter flags
	tfxEffectStateFlags_enable_global_forces                    = 1 << 17,      //Value of the effect-level global forces override
	tfxEffectStateFlags_no_tween                                = 1 << 20
} tfx_effect_state_flag_bits;

typedef enum {
	tfxAttributeNodeFlags_none                                  = 0,
	tfxAttributeNodeFlags_is_curve                              = 1 << 0,
	tfxAttributeNodeFlags_is_left_curve                         = 1 << 1,
	tfxAttributeNodeFlags_is_right_curve                        = 1 << 2,
	tfxAttributeNodeFlags_curves_initialised                    = 1 << 3,
	tfxAttributeNodeFlags_path_node_accumulate                  = 1 << 4,
} tfx_attribute_node_flag_bits;

typedef enum {
	tfxAnimationFlags_none                                      = 0,
	tfxAnimationFlags_loop                                      = 1 << 0,
	tfxAnimationFlags_seamless                                  = 1 << 1,
	tfxAnimationFlags_needs_recording                           = 1 << 2,
	tfxAnimationFlags_export_with_transparency                  = 1 << 3,
	tfxAnimationFlags_auto_set_length                           = 1 << 4,
	tfxAnimationFlags_reverse                                   = 1 << 5,
} tfx_animation_flag_bits;

typedef enum {
	tfx_perspective_view            							= 1,
	tfx_isometric_view              							= 1 << 1,
	tfx_flat_view                   							= 1 << 2,
	tfx_3d_views                    							= tfx_isometric_view | tfx_perspective_view
} tfx_render_view_mode;

typedef enum {
	tfxAnimationInstanceFlags_none                              = 0,
	tfxAnimationInstanceFlags_loop                              = 1 << 0,
} tfx_animation_instance_flag_bits;

typedef enum {
	tfxAnimationManagerFlags_none                               = 0,
	tfxAnimationManagerFlags_has_animated_shapes                = 1 << 0,
	tfxAnimationManagerFlags_initialised                        = 1 << 1,
} tfx_animation_manager_flag_bits;

typedef enum {
	tfxPresetPath_vline  			                            = 0,
	tfxPresetPath_hline,
	tfxPresetPath_ring,
	tfxPresetPath_flat_ring,
	tfxPresetPath_spiral720,
	tfxPresetPath_spiral_ball,
	tfxPresetPath_whirlpool,
	tfxPresetPath_triangle,
	tfxPresetPath_loop,
	tfxPresetPath_whispy_loop,
	tfxPresetPath_whispy_loops,
	tfxPresetPath_infinity_loop1,
	tfxPresetPath_infinity_loop2,
	tfxPresetPath_fly_path,
	tfxPresetPath_meander,
	tfxPresetPath_max_presets
} tfx_preset_path;

//Array_sizes
typedef enum {
	tfxArraySize_segment_bucket = tfxMAX_SEGMENT_COUNT / tfxMIN_SEGMENT_COUNT,
} tfx_array_sizes;

//-----------------------------------------------------------
//Constants
//-----------------------------------------------------------

const float tfxMIN_FLOAT = -2147483648.f;
const float tfxMAX_FLOAT = 2147483647.f;
const tfxU32 tfxMAX_UINT = 4294967295;
const int tfxMAX_INT = INT_MAX;
const int tfxMIN_INT = INT_MIN;
const tfxS64 tfxMAX_64i = LLONG_MAX;
const tfxS64 tfxMIN_64i = LLONG_MIN;
const tfxU64 tfxMAX_64u = ULLONG_MAX;
const tfxWideArray tfx180RadiansWide = tfxWideSetConst(3.14159f);
const float tfxGAMMA = 1.f;
#if defined(__x86_64__) || defined(_M_X64)
typedef tfxU64 tfxAddress;
#else
typedef tfxU32 tfxAddress;
#endif
#define tfxSPRITE_SIZE_SSCALE	(64.f / 32767.f)

#define tfxMAX_PATH_NODES 1024

//These constants are the min an max levels for the emitter attribute graphs
const float tfxLIFE_MAX = 100000.f;


const float tfxANGLE_MAX = 1080.f;


const float tfxEMISSION_RANGE_MAX = 180.f;

const float tfxDIMENSIONS_MAX = 4000.f;

const float tfxVELOCITY_MAX = 10000.f;


const float tfxWEIGHT_MAX = 2500.f;


const float tfxSPIN_MAX = 2000.f;


const float tfxDIRECTION_OVERTIME_MAX = 4320.f;

const float tfxFRAMERATE_MAX = 200.f;


//-----------------------------------------------------------
//Section: Preset_spline_paths
//-----------------------------------------------------------
#define tfx__array_size(array) sizeof(array) / sizeof(array[0])

const float tfx__path_preset_vline[96] = {
	0.000000f, 0.000000f, 0.000000f, 0.000000f, 0.250000f, 0.000000f, 0.000000f, 0.500000f, 0.000000f, 0.000000f, 0.750000f, 0.000000f, 0.000000f, 1.000000f, 0.000000f, 0.000000f, 1.250000f, 0.000000f, 0.000000f, 1.500000f, 0.000000f, 0.000000f, 1.750000f, 0.000000f, 
	0.000000f, 2.000000f, 0.000000f, 0.000000f, 2.250000f, 0.000000f, 0.000000f, 2.500000f, 0.000000f, 0.000000f, 2.750000f, 0.000000f, 0.000000f, 3.000000f, 0.000000f, 0.000000f, 3.250000f, 0.000000f, 0.000000f, 3.500000f, 0.000000f, 0.000000f, 3.750000f, 0.000000f, 
	0.000000f, 4.000000f, 0.000000f, 0.000000f, 4.250000f, 0.000000f, 0.000000f, 4.500000f, 0.000000f, 0.000000f, 4.750000f, 0.000000f, 0.000000f, 5.000000f, 0.000000f, 0.000000f, 5.250000f, 0.000000f, 0.000000f, 5.500000f, 0.000000f, 0.000000f, 5.750000f, 0.000000f, 
	0.000000f, 6.000000f, 0.000000f, 0.000000f, 6.250000f, 0.000000f, 0.000000f, 6.500000f, 0.000000f, 0.000000f, 6.750000f, 0.000000f, 0.000000f, 7.000000f, 0.000000f, 0.000000f, 7.250000f, 0.000000f, 0.000000f, 7.500000f, 0.000000f, 0.000000f, 7.750000f, 0.000000f
};

const float tfx__path_preset_hline[96] = {
	0.000000f, 0.000000f, 0.000000f, 0.250000f, 0.000000f, 0.000000f, 0.500000f, 0.000000f, 0.000000f, 0.750000f, 0.000000f, 0.000000f, 1.000000f, 0.000000f, 0.000000f, 1.250000f, 0.000000f, 0.000000f, 1.500000f, 0.000000f, 0.000000f, 1.750000f, 0.000000f, 0.000000f, 
	2.000000f, 0.000000f, 0.000000f, 2.250000f, 0.000000f, 0.000000f, 2.500000f, 0.000000f, 0.000000f, 2.750000f, 0.000000f, 0.000000f, 3.000000f, 0.000000f, 0.000000f, 3.250000f, 0.000000f, 0.000000f, 3.500000f, 0.000000f, 0.000000f, 3.750000f, 0.000000f, 0.000000f, 
	4.000000f, 0.000000f, 0.000000f, 4.250000f, 0.000000f, 0.000000f, 4.500000f, 0.000000f, 0.000000f, 4.750000f, 0.000000f, 0.000000f, 5.000000f, 0.000000f, 0.000000f, 5.250000f, 0.000000f, 0.000000f, 5.500000f, 0.000000f, 0.000000f, 5.750000f, 0.000000f, 0.000000f, 
	6.000000f, 0.000000f, 0.000000f, 6.250000f, 0.000000f, 0.000000f, 6.500000f, 0.000000f, 0.000000f, 6.750000f, 0.000000f, 0.000000f, 7.000000f, 0.000000f, 0.000000f, 7.250000f, 0.000000f, 0.000000f, 7.500000f, 0.000000f, 0.000000f, 7.750000f, 0.000000f, 0.000000f
};

const float tfx__path_preset_ring[102] = {
	0.000000f, 0.000000f, 0.000000f, 0.000000f, 0.496584f, 0.050498f, 0.000000f, 0.972837f, 0.199923f, 0.000000f, 1.409262f, 0.442159f, 0.000000f, 1.787992f, 0.767288f, 0.000000f, 2.093522f, 1.161999f, 0.000000f, 2.313342f, 1.610134f, 0.000000f, 2.438454f, 2.093344f, 
	0.000000f, 2.463735f, 2.591848f, 0.000000f, 2.388151f, 3.085237f, 0.000000f, 2.214795f, 3.553311f, 0.000000f, 1.950766f, 3.976907f, 0.000000f, 1.606872f, 4.338683f, 0.000000f, 1.197192f, 4.623828f, 0.000000f, 0.738499f, 4.820669f, 0.000000f, 0.249572f, 4.921146f, 
	0.000000f, -0.249572f, 4.921146f, 0.000000f, -0.738500f, 4.820669f, 0.000000f, -1.197192f, 4.623828f, 0.000000f, -1.606872f, 4.338683f, 0.000000f, -1.950766f, 3.976906f, 0.000000f, -2.214796f, 3.553310f, 0.000000f, -2.388151f, 3.085236f, 0.000000f, -2.463735f, 2.591847f, 
	0.000000f, -2.438454f, 2.093344f, 0.000000f, -2.313342f, 1.610133f, 0.000000f, -2.093522f, 1.162000f, 0.000000f, -1.787992f, 0.767288f, 0.000000f, -1.409262f, 0.442159f, 0.000000f, -0.972837f, 0.199923f, 0.000000f, -0.496583f, 0.050498f, 0.000000f, 0.000000f, 0.000000f, 
	0.000000f, 0.496584f, 0.050498f, 0.000000f, 0.972837f, 0.199923f
}; 

 
const float tfx__path_preset_flat_ring[102] = {
	-0.496584f, 0.497365f, 0.100989f, 0.000000f, 0.496584f, 0.050498f, 0.496584f, 0.497366f, 0.100988f, 0.972836f, 0.499680f, 0.250395f, 1.409254f, 0.503429f, 0.492603f, 1.788014f, 0.508467f, 0.817689f, 2.093529f, 0.514578f, 1.212354f, 2.313358f, 0.521515f, 1.660432f, 
	2.438463f, 0.528997f, 2.143584f, 2.463756f, 0.536718f, 2.642038f, 2.388158f, 0.544355f, 3.135355f, 2.214803f, 0.551601f, 3.603376f, 1.950770f, 0.558159f, 4.026901f, 1.606868f, 0.563765f, 4.388653f, 1.197189f, 0.568178f, 4.673762f, 0.738498f, 0.571222f, 4.870571f, 
	0.249572f, 0.572777f, 4.971040f, -0.249573f, 0.572777f, 4.971035f, -0.738498f, 0.571226f, 4.870591f, -1.197197f, 0.568175f, 4.673766f, -1.606884f, 0.563758f, 4.388648f, -1.950765f, 0.558157f, 4.026912f, -2.214801f, 0.551597f, 3.603371f, -2.388153f, 0.544351f, 3.135355f, 
	-2.463733f, 0.536715f, 2.642040f, -2.438456f, 0.528996f, 2.143587f, -2.313348f, 0.521512f, 1.660436f, -2.093539f, 0.514572f, 1.212360f, -1.787986f, 0.508463f, 0.817693f, -1.409262f, 0.503430f, 0.492603f, -0.972837f, 0.499680f, 0.250396f, -0.496584f, 0.497365f, 0.100989f, 
	0.000000f, 0.496584f, 0.050498f, 0.496584f, 0.497366f, 0.100988f
};

const float tfx__path_preset_spiral720[96] = {
	2.000000f, 0.000000f, 0.000000f, 1.837916f, 0.258065f, 0.788712f, 1.377934f, 0.516129f, 1.449586f, 0.694610f, 0.774194f, 1.875504f, -0.101298f, 1.032258f, 1.997433f, -0.880788f, 1.290323f, 1.795609f, -1.517516f, 1.548387f, 1.302745f, -1.908279f, 1.806452f, 0.598726f, 
	-1.989738f, 2.064516f, -0.202337f, -1.748693f, 2.322581f, -0.970605f, -1.224211f, 2.580645f, -1.581552f, -0.501304f, 2.838710f, -1.936155f, 0.302857f, 3.096774f, -1.976936f, 1.057930f, 3.354839f, -1.697288f, 1.641528f, 3.612903f, -1.142535f, 1.959060f, 3.870968f, -0.402595f, 
	1.959059f, 4.129032f, 0.402599f, 1.641525f, 4.387096f, 1.142539f, 1.057926f, 4.645161f, 1.697290f, 0.302853f, 4.903226f, 1.976937f, -0.501307f, 5.161290f, 1.936154f, -1.224214f, 5.419354f, 1.581550f, -1.748694f, 5.677419f, 0.970602f, -1.989739f, 5.935484f, 0.202334f, 
	-1.908278f, 6.193548f, -0.598729f, -1.517514f, 6.451612f, -1.302747f, -0.880785f, 6.709677f, -1.795611f, -0.101295f, 6.967742f, -1.997433f, 0.694614f, 7.225806f, -1.875503f, 1.377937f, 7.483871f, -1.449583f, 1.837917f, 7.741935f, -0.788708f, 2.000000f, 8.000000f, 0.000005f
};

const float tfx__path_preset_spiral_ball[192] = {
	0.000000f, 0.000000f, 0.000000f, 0.164738f, 0.126984f, 0.112317f, 0.145505f, 0.253968f, 0.370740f, -0.132660f, 0.380952f, 0.581222f, -0.581006f, 0.507937f, 0.539094f, -0.976005f, 0.634921f, 0.147109f, -1.062261f, 0.761905f, -0.511558f, -0.684040f, 0.888889f, -1.184793f, 
	0.116111f, 1.015873f, -1.549395f, 1.082089f, 1.142857f, -1.356896f, 1.828026f, 1.269841f, -0.563871f, 1.993077f, 1.396825f, 0.614784f, 1.404896f, 1.523810f, 1.761686f, 0.180488f, 1.650794f, 2.408464f, -1.285576f, 1.777778f, 2.226681f, -2.451258f, 1.904762f, 1.180464f, 
	-2.831485f, 2.031746f, -0.426776f, -2.198516f, 2.158730f, -2.039921f, -0.695899f, 2.285714f, -3.048916f, 1.186532f, 2.412699f, -3.023249f, 2.776244f, 2.539683f, -1.892820f, 3.464102f, 2.666667f, -0.000009f, 2.940992f, 2.793651f, 2.005122f, 1.332053f, 2.920635f, 3.393983f, 
	-0.828542f, 3.047619f, 3.630142f, -2.779509f, 3.174603f, 2.579029f, -3.807487f, 3.301588f, 0.573904f, -3.513527f, 3.428572f, -1.692004f, -1.969634f, 3.555556f, -3.411464f, 0.296578f, 3.682540f, -3.957861f, 2.486967f, 3.809524f, -3.118597f, 3.821096f, 3.936508f, -1.178679f, 
	3.821111f, 4.063492f, 1.178628f, 2.487008f, 4.190476f, 3.118563f, 0.296631f, 4.317461f, 3.957857f, -1.969588f, 4.444445f, 3.411490f, -3.513505f, 4.571429f, 1.692051f, -3.807495f, 4.698413f, -0.573853f, -2.779543f, 4.825397f, -2.578992f, -0.828590f, 4.952381f, -3.630131f, 
	1.332008f, 5.079365f, -3.394000f, 2.940965f, 5.206349f, -2.005161f, 3.464102f, 5.333333f, -0.000037f, 2.776269f, 5.460318f, 1.892783f, 1.186572f, 5.587302f, 3.023233f, -0.695859f, 5.714286f, 3.048925f, -2.198489f, 5.841270f, 2.039950f, -2.831479f, 5.968254f, 0.426814f, 
	-2.451273f, 6.095239f, -1.180431f, -1.285605f, 6.222223f, -2.226664f, 0.180456f, 6.349207f, -2.408466f, 1.404872f, 6.476191f, -1.761705f, 1.993068f, 6.603175f, -0.614812f, 1.828034f, 6.730159f, 0.563844f, 1.082106f, 6.857143f, 1.356881f, 0.116130f, 6.984128f, 1.549393f, 
	-0.684028f, 7.111112f, 1.184799f, -1.062256f, 7.238096f, 0.511567f, -0.976006f, 7.365080f, -0.147102f, -0.581009f, 7.492064f, -0.539091f, -0.132663f, 7.619048f, -0.581221f, 0.145504f, 7.746032f, -0.370741f, 0.164738f, 7.873016f, -0.112317f, -0.000000f, 8.000000f, 0.000000f
};

const float tfx__path_preset_triangle[153] = {
	2.000023f, -0.031998f, 2.149641f, 2.000017f, -0.000016f, 1.749991f, 2.000014f, -0.000011f, 1.500001f, 2.000014f, -0.000012f, 1.249997f, 2.000011f, -0.000009f, 0.999994f, 2.000007f, -0.000006f, 0.750001f, 2.000005f, -0.000003f, 0.499995f, 2.000004f, 0.000001f, 0.250000f, 
	2.000000f, 0.000000f, 0.000000f, 1.999997f, -0.000002f, -0.249999f, 1.999997f, 0.000003f, -0.499998f, 1.999990f, 0.000006f, -0.750004f, 1.999987f, 0.000009f, -0.999995f, 1.999988f, 0.000013f, -1.249999f, 1.999984f, 0.000011f, -1.500003f, 1.999980f, 0.000017f, -1.749989f, 
	1.999976f, 0.000013f, -1.999991f, 1.999982f, 0.216520f, -1.875003f, 1.999985f, 0.433024f, -1.749983f, 1.999988f, 0.649529f, -1.624991f, 1.999986f, 0.866037f, -1.499987f, 1.999988f, 1.082540f, -1.374986f, 1.999995f, 1.299042f, -1.249981f, 1.999990f, 1.515547f, -1.124981f, 
	1.999994f, 1.732054f, -0.999978f, 1.999997f, 1.948562f, -0.874979f, 1.999997f, 2.165062f, -0.749977f, 2.000000f, 2.381576f, -0.624980f, 2.000002f, 2.598070f, -0.499979f, 1.999998f, 2.814576f, -0.374981f, 2.000005f, 3.031076f, -0.249974f, 2.000004f, 3.247581f, -0.124973f, 
	2.000012f, 3.464082f, 0.000031f, 2.000006f, 3.247582f, 0.125023f, 2.000008f, 3.031068f, 0.250023f, 2.000009f, 2.814576f, 0.375022f, 2.000010f, 2.598064f, 0.500018f, 2.000013f, 2.381555f, 0.625019f, 2.000011f, 2.165051f, 0.750016f, 2.000012f, 1.948545f, 0.875012f, 
	2.000012f, 1.732035f, 1.000010f, 2.000012f, 1.515533f, 1.125007f, 2.000014f, 1.299023f, 1.250004f, 2.000015f, 1.082518f, 1.375001f, 2.000019f, 0.866011f, 1.500007f, 2.000020f, 0.649503f, 1.624998f, 2.000020f, 0.433000f, 1.749994f, 2.000018f, 0.224505f, 1.861108f, 
	2.000019f, 0.024916f, 1.934911f, 2.000017f, -0.000016f, 1.749991f, 2.000014f, -0.000011f, 1.500001f
};

const float tfx__path_preset_whirpool[144] = {
	0.400000f, 0.000000f, 0.000000f, 0.384224f, 0.170213f, 0.078118f, 0.339605f, 0.340426f, 0.144351f, 0.272871f, 0.510638f, 0.189204f, 0.193099f, 0.680851f, 0.206407f, 0.110451f, 0.851064f, 0.192974f, 0.035343f, 1.021277f, 0.148923f, -0.021956f, 1.191489f, 0.077072f, 
	-0.051617f, 1.361702f, -0.016844f, -0.044814f, 1.531915f, -0.123710f, 0.005076f, 1.702128f, -0.230557f, 0.100556f, 1.872340f, -0.320578f, 0.237647f, 2.042553f, -0.374218f, 0.403721f, 2.212766f, -0.371743f, 0.576430f, 2.382979f, -0.297264f, 0.724632f, 2.553191f, -0.143712f, 
	0.811930f, 2.723404f, 0.082297f, 0.802886f, 2.893617f, 0.357090f, 0.671199f, 3.063830f, 0.639517f, 0.408413f, 3.234042f, 0.874536f, 0.031124f, 3.404255f, 1.001168f, -0.415472f, 3.574468f, 0.964120f, -0.859555f, 3.744681f, 0.727343f, -1.211131f, 3.914893f, 0.286825f, 
	-1.376618f, 4.085106f, -0.320462f, -1.277732f, 4.255319f, -1.014406f, -0.871450f, 4.425532f, -1.678399f, -0.166918f, 4.595745f, -2.175241f, 0.764995f, 4.765957f, -2.370820f, 1.793030f, 4.936170f, -2.162077f, 2.739625f, 5.106383f, -1.504222f, 3.407241f, 5.276596f, -0.431332f, 
	3.613751f, 5.446808f, 0.935123f, 3.231270f, 5.617021f, 2.393770f, 2.221145f, 5.787234f, 3.688119f, 0.657393f, 5.957447f, 4.546606f, -1.268013f, 6.127659f, 4.732430f, -3.262012f, 6.297872f, 4.094887f, -4.969662f, 6.468085f, 2.612348f, -6.031480f, 6.638298f, 0.417148f, 
	-6.150524f, 6.808510f, -2.205142f, -5.157697f, 6.978723f, -4.845751f, -3.062493f, 7.148936f, -7.030491f, -0.077440f, 7.319149f, -8.298226f, 3.392055f, 7.489361f, -8.287976f, 6.795220f, 7.659574f, -6.819407f, 9.516871f, 7.829787f, -3.950694f, 10.981000f, 8.000000f, 0.000001f
};

const float tfx__path_preset_loop[192] = {
	0.000000f, 0.000000f, 0.000000f, 0.250000f, 0.000000f, 0.000000f, 0.500000f, 0.000000f, 0.000000f, 0.750000f, 0.000000f, 0.000000f, 1.000000f, 0.000000f, 0.000000f, 1.250000f, 0.000000f, 0.000000f, 1.500000f, 0.000000f, 0.000000f, 1.750000f, 0.000000f, 0.000000f, 
	2.000000f, 0.000000f, 0.000000f, 2.250000f, 0.000000f, 0.000000f, 2.500000f, 0.000000f, 0.000000f, 2.750000f, 0.000000f, 0.000000f, 3.000000f, 0.000000f, 0.000000f, 3.250000f, 0.000000f, 0.000000f, 3.500000f, 0.000000f, 0.000000f, 3.750000f, 0.000000f, 0.000000f, 
	4.000000f, 0.000000f, 0.000000f, 4.248292f, 0.025249f, 0.000000f, 4.486419f, 0.099962f, 0.000000f, 4.704631f, 0.221079f, 0.000000f, 4.893996f, 0.383644f, 0.000000f, 5.046761f, 0.581000f, 0.000000f, 5.156671f, 0.805067f, 0.000000f, 5.219227f, 1.046672f, 0.000000f, 
	5.231868f, 1.295924f, 0.000000f, 5.194076f, 1.542618f, 0.000000f, 5.107398f, 1.776655f, 0.000000f, 4.975383f, 1.988454f, 0.000000f, 4.803436f, 2.169342f, 0.000000f, 4.598596f, 2.311914f, 0.000000f, 4.369250f, 2.410335f, 0.000000f, 4.124786f, 2.460573f, 0.000000f, 
	3.875214f, 2.460573f, 0.000000f, 3.630750f, 2.410335f, 0.000000f, 3.401404f, 2.311914f, 0.000000f, 3.196564f, 2.169341f, 0.000000f, 3.024617f, 1.988453f, 0.000000f, 2.892602f, 1.776655f, 0.000000f, 2.805924f, 1.542618f, 0.000000f, 2.768132f, 1.295924f, 0.000000f, 
	2.780773f, 1.046672f, 0.000000f, 2.843329f, 0.805066f, 0.000000f, 2.953239f, 0.581000f, 0.000000f, 3.106004f, 0.383644f, 0.000000f, 3.295369f, 0.221079f, 0.000000f, 3.513582f, 0.099962f, 0.000000f, 3.751708f, 0.025249f, 0.000000f, 4.000000f, 0.000000f, 0.000000f, 
	4.248292f, -0.003906f, 0.000000f, 4.497859f, -0.003063f, 0.000000f, 4.747427f, -0.002220f, 0.000000f, 4.997021f, -0.001377f, 0.000000f, 5.246576f, -0.000533f, 0.000000f, 5.496140f, 0.000310f, 0.000000f, 5.745711f, 0.001153f, 0.000000f, 5.995277f, 0.001996f, 0.000000f, 
	6.244858f, 0.002839f, 0.000000f, 6.494419f, 0.003682f, 0.000000f, 6.744004f, 0.004525f, 0.000000f, 6.993561f, 0.005368f, 0.000000f, 7.243145f, 0.006211f, 0.000000f, 7.492707f, 0.007054f, 0.000000f, 7.742268f, 0.007898f, 0.000000f, 7.991854f, 0.008740f, 0.000000f
};

const float tfx__path_preset_whispy_loop[288] = {
	-17.304842f, 1.473904f, 0.000000f, -16.850300f, 1.496524f, 0.000000f, -16.396023f, 1.513536f, 0.000000f, -15.942352f, 1.520732f, 0.000000f, -15.489708f, 1.515554f, 0.000000f, -15.038718f, 1.496492f, 0.000000f, -14.590525f, 1.462688f, 0.000000f, -14.146774f, 1.414106f, 0.000000f, 
	-13.708881f, 1.351725f, 0.000000f, -13.277054f, 1.277372f, 0.000000f, -12.849972f, 1.193340f, 0.000000f, -12.425500f, 1.101992f, 0.000000f, -12.001793f, 1.005327f, 0.000000f, -11.577856f, 0.904556f, 0.000000f, -11.153130f, 0.800006f, 0.000000f, -10.726491f, 0.691534f, 0.000000f, 
	-10.295582f, 0.579239f, 0.000000f, -9.857334f, 0.464145f, 0.000000f, -9.409528f, 0.348644f, 0.000000f, -8.952070f, 0.236598f, 0.000000f, -8.486689f, 0.132937f, 0.000000f, -8.015314f, 0.042629f, 0.000000f, -7.539016f, -0.030528f, 0.000000f, -7.058889f, -0.084389f, 0.000000f, 
	-6.578042f, -0.117661f, 0.000000f, -6.102313f, -0.128383f, 0.000000f, -5.638580f, -0.113012f, 0.000000f, -5.192001f, -0.066837f, 0.000000f, -4.764553f, 0.014874f, 0.000000f, -4.355896f, 0.136099f, 0.000000f, -3.965680f, 0.299964f, 0.000000f, -3.595729f, 0.508557f, 0.000000f, 
	-3.251173f, 0.762077f, 0.000000f, -2.940368f, 1.057937f, 0.000000f, -2.673671f, 1.390961f, 0.000000f, -2.461322f, 1.754601f, 0.000000f, -2.311167f, 2.141892f, 0.000000f, -2.227362f, 2.545393f, 0.000000f, -2.210760f, 2.956773f, 0.000000f, -2.260533f, 3.366733f, 0.000000f, 
	-2.375752f, 3.764924f, 0.000000f, -2.555672f, 4.139495f, 0.000000f, -2.798370f, 4.477067f, 0.000000f, -3.098571f, 4.763999f, 0.000000f, -3.446198f, 4.988232f, 0.000000f, -3.826763f, 5.140059f, 0.000000f, -4.223272f, 5.211694f, 0.000000f, -4.618288f, 5.197400f, 0.000000f, 
	-4.995145f, 5.095395f, 0.000000f, -5.338679f, 4.910221f, 0.000000f, -5.636212f, 4.653164f, 0.000000f, -5.878634f, 4.339877f, 0.000000f, -6.060548f, 3.986773f, 0.000000f, -6.179080f, 3.608354f, 0.000000f, -6.232460f, 3.216405f, 0.000000f, -6.219676f, 2.820448f, 0.000000f, 
	-6.141235f, 2.428468f, 0.000000f, -5.999877f, 2.047423f, 0.000000f, -5.800480f, 1.683519f, 0.000000f, -5.549352f, 1.342267f, 0.000000f, -5.253495f, 1.028161f, 0.000000f, -4.920047f, 0.744088f, 0.000000f, -4.555899f, 0.490928f, 0.000000f, -4.167542f, 0.267760f, 0.000000f, 
	-3.761050f, 0.072621f, 0.000000f, -3.341917f, -0.096637f, 0.000000f, -2.914650f, -0.241756f, 0.000000f, -2.482347f, -0.363877f, 0.000000f, -2.046430f, -0.463680f, 0.000000f, -1.606515f, -0.541768f, 0.000000f, -1.160533f, -0.599191f, 0.000000f, -0.705566f, -0.637927f, 0.000000f, 
	-0.239610f, -0.660939f, 0.000000f, 0.236498f, -0.671498f, 0.000000f, 0.718370f, -0.672033f, 0.000000f, 1.199346f, -0.663326f, 0.000000f, 1.673147f, -0.644822f, 0.000000f, 2.136246f, -0.615810f, 0.000000f, 2.588543f, -0.576493f, 0.000000f, 3.032221f, -0.528202f, 0.000000f, 
	3.469941f, -0.472900f, 0.000000f, 3.903761f, -0.412569f, 0.000000f, 4.335147f, -0.348808f, 0.000000f, 4.765448f, -0.282610f, 0.000000f, 5.196054f, -0.214412f, 0.000000f, 5.628194f, -0.144536f, 0.000000f, 6.062728f, -0.073901f, 0.000000f, 6.500143f, -0.004499f, 0.000000f, 
	6.940607f, 0.060715f, 0.000000f, 7.384008f, 0.118218f, 0.000000f, 7.830073f, 0.164109f, 0.000000f, 8.278580f, 0.194239f, 0.000000f, 8.729328f, 0.204941f, 0.000000f, 9.181557f, 0.194458f, 0.000000f, 9.633205f, 0.164099f, 0.000000f, 10.080896f, 0.118246f, 0.000000f
};

const float tfx__path_preset_whispy_loops[294] = {
	-7.529158f, 1.681942f, 0.000000f, -7.142783f, 1.568462f, 0.000000f, -6.752921f, 1.464058f, 0.000000f, -6.357323f, 1.372115f, 0.000000f, -5.955426f, 1.289967f, 0.000000f, -5.548116f, 1.213203f, 0.000000f, -5.137207f, 1.139685f, 0.000000f, -4.724632f, 1.069985f, 0.000000f, 
	-4.311468f, 1.005310f, 0.000000f, -3.897368f, 0.945646f, 0.000000f, -3.480921f, 0.889453f, 0.000000f, -3.060801f, 0.834207f, 0.000000f, -2.637120f, 0.776676f, 0.000000f, -2.212366f, 0.712569f, 0.000000f, -1.791649f, 0.635771f, 0.000000f, -1.382326f, 0.537690f, 0.000000f, 
	-0.993393f, 0.407589f, 0.000000f, -0.635212f, 0.234615f, 0.000000f, -0.319977f, 0.011205f, 0.000000f, -0.062630f, -0.263470f, 0.000000f, 0.118950f, -0.581136f, 0.000000f, 0.206083f, -0.923580f, 0.000000f, 0.184580f, -1.263960f, 0.000000f, 0.051539f, -1.570868f, 0.000000f, 
	-0.180424f, -1.814339f, 0.000000f, -0.484455f, -1.970956f, 0.000000f, -0.825052f, -2.025717f, 0.000000f, -1.164404f, -1.971745f, 0.000000f, -1.467618f, -1.810746f, 0.000000f, -1.707023f, -1.554492f, 0.000000f, -1.865399f, -1.224327f, 0.000000f, -1.937004f, -0.847059f, 0.000000f, 
	-1.925545f, -0.449528f, 0.000000f, -1.839723f, -0.054994f, 0.000000f, -1.688502f, 0.317772f, 0.000000f, -1.478510f, 0.653783f, 0.000000f, -1.214314f, 0.941115f, 0.000000f, -0.900278f, 1.171363f, 0.000000f, -0.542412f, 1.341232f, 0.000000f, -0.149442f, 1.453624f, 0.000000f, 
	0.267423f, 1.516608f, 0.000000f, 0.696457f, 1.540513f, 0.000000f, 1.128368f, 1.535012f, 0.000000f, 1.558161f, 1.507956f, 0.000000f, 1.984687f, 1.465991f, 0.000000f, 2.409075f, 1.415664f, 0.000000f, 2.833758f, 1.363911f, 0.000000f, 3.261790f, 1.317908f, 0.000000f, 
	3.695247f, 1.284855f, 0.000000f, 4.133231f, 1.271930f, 0.000000f, 4.571299f, 1.286333f, 0.000000f, 5.002564f, 1.335258f, 0.000000f, 5.418790f, 1.425668f, 0.000000f, 5.810287f, 1.563913f, 0.000000f, 6.165227f, 1.755153f, 0.000000f, 6.469427f, 2.001976f, 0.000000f, 
	6.707106f, 2.301856f, 0.000000f, 6.862802f, 2.644515f, 0.000000f, 6.924239f, 3.011183f, 0.000000f, 6.885045f, 3.376563f, 0.000000f, 6.746232f, 3.712410f, 0.000000f, 6.516541f, 3.991571f, 0.000000f, 6.212396f, 4.192028f, 0.000000f, 5.857466f, 4.299921f, 0.000000f, 
	5.481092f, 4.309883f, 0.000000f, 5.115286f, 4.222881f, 0.000000f, 4.790731f, 4.044353f, 0.000000f, 4.532431f, 3.784601f, 0.000000f, 4.356110f, 3.459824f, 0.000000f, 4.267026f, 3.090841f, 0.000000f, 4.261900f, 2.699294f, 0.000000f, 4.332578f, 2.304014f, 0.000000f, 
	4.469344f, 1.919820f, 0.000000f, 4.663035f, 1.558138f, 0.000000f, 4.906178f, 1.227414f, 0.000000f, 5.193066f, 0.932661f, 0.000000f, 5.518806f, 0.675352f, 0.000000f, 5.878119f, 0.454511f, 0.000000f, 6.264873f, 0.268129f, 0.000000f, 6.672329f, 0.113816f, 0.000000f, 
	7.093729f, -0.011237f, 0.000000f, 7.523129f, -0.110162f, 0.000000f, 7.956268f, -0.185786f, 0.000000f, 8.390854f, -0.239843f, 0.000000f, 8.825981f, -0.272614f, 0.000000f, 9.261103f, -0.283194f, 0.000000f, 9.695192f, -0.270282f, 0.000000f, 10.126706f, -0.233271f, 0.000000f, 
	10.554363f, -0.173190f, 0.000000f, 10.977834f, -0.092745f, 0.000000f, 11.397480f, 0.004512f, 0.000000f, 11.813650f, 0.114647f, 0.000000f, 12.226837f, 0.232563f, 0.000000f, 12.638742f, 0.350849f, 0.000000f, 13.052684f, 0.460319f, 0.000000f, 13.472228f, 0.553206f, 0.000000f, 
	13.898808f, 0.627570f, 0.000000f, 14.330275f, 0.689663f, 0.000000f
};

const float tfx__path_preset_infinity_loop1[204] = {
	0.000000f, 0.972837f, 0.199923f, 0.000000f, 0.474194f, 0.222251f, 0.000000f, 0.972837f, 0.199923f, 0.000000f, 1.465767f, 0.278430f, 0.000000f, 1.932805f, 0.454554f, 0.000000f, 2.354820f, 0.721089f, 0.000000f, 2.714549f, 1.067117f, 0.000000f, 2.997271f, 1.478482f, 
	0.000000f, 3.191392f, 1.938331f, 0.000000f, 3.288966f, 2.427840f, 0.000000f, 3.286007f, 2.926978f, 0.000000f, 3.182640f, 3.415303f, 0.000000f, 2.983083f, 3.872824f, 0.000000f, 2.695518f, 4.280817f, 0.000000f, 2.331704f, 4.622559f, 0.000000f, 1.906557f, 4.884069f, 
	0.000000f, 1.437469f, 5.054635f, 0.000000f, 0.943642f, 5.127299f, 0.000000f, 0.445299f, 5.099059f, 0.000000f, -0.037162f, 4.971093f, 0.000000f, -0.483981f, 4.748613f, 0.000000f, -0.876878f, 4.440752f, 0.000000f, -1.199755f, 4.060121f, 0.000000f, -1.439392f, 3.622257f, 
	0.000000f, -1.585991f, 3.145127f, 0.000000f, -1.633552f, 2.648251f, 0.000000f, -1.580106f, 2.151973f, 0.000000f, -1.427860f, 1.676617f, 0.000000f, -1.183049f, 1.241638f, 0.000000f, -0.855691f, 0.864840f, 0.000000f, -0.459175f, 0.561658f, 0.000000f, -0.009749f, 0.344497f, 
	0.000000f, 0.474194f, 0.222251f, 0.000000f, 0.972837f, 0.199923f, 0.000000f, 1.466098f, 0.128941f, 0.000000f, 1.936032f, -0.036906f, 0.000000f, 2.364573f, -0.291246f, 0.000000f, 2.735264f, -0.624307f, 0.000000f, 3.033877f, -1.023285f, 0.000000f, 3.248895f, -1.472852f, 
	0.000000f, 3.372081f, -1.955724f, 0.000000f, 3.398690f, -2.453358f, 0.000000f, 3.327711f, -2.946620f, 0.000000f, 3.161860f, -3.416557f, 0.000000f, 2.907515f, -3.845119f, 0.000000f, 2.574457f, -4.215808f, 0.000000f, 2.175478f, -4.514409f, 0.000000f, 1.725917f, -4.729424f, 
	0.000000f, 1.243040f, -4.852621f, 0.000000f, 0.745410f, -4.879203f, 0.000000f, 0.252149f, -4.808245f, 0.000000f, -0.217784f, -4.642383f, 0.000000f, -0.646332f, -4.388041f, 0.000000f, -1.017027f, -4.054993f, 0.000000f, -1.315619f, -3.656011f, 0.000000f, -1.530642f, -3.206446f, 
	0.000000f, -1.653824f, -2.723568f, 0.000000f, -1.680438f, -2.225932f, 0.000000f, -1.609451f, -1.732673f, 0.000000f, -1.443605f, -1.262736f, 0.000000f, -1.189268f, -0.834186f, 0.000000f, -0.856214f, -0.463492f, 0.000000f, -0.457235f, -0.164897f, 0.000000f, -0.007671f, 0.050126f, 
	0.000000f, 0.475207f, 0.173310f, 0.000000f, 0.972837f, 0.199923f, 0.000000f, 0.474194f, 0.222251f, 0.000000f, 0.972837f, 0.199923f
};

const float tfx__path_preset_infinity_loop2[198] = {
	0.000000f, 0.144379f, -0.368948f, 0.000000f, 0.546153f, -0.013604f, 0.000000f, 0.964475f, 0.304307f, 0.000000f, 1.355363f, 0.692264f, 0.000000f, 1.711848f, 1.152925f, 0.000000f, 2.026991f, 1.680841f, 0.000000f, 2.294327f, 2.260695f, 0.000000f, 2.508458f, 2.867810f, 
	0.000000f, 2.658038f, 3.482686f, 0.000000f, 2.731355f, 4.100725f, 0.000000f, 2.725789f, 4.706430f, 0.000000f, 2.641743f, 5.272020f, 0.000000f, 2.482731f, 5.777150f, 0.000000f, 2.255292f, 6.206300f, 0.000000f, 1.968747f, 6.548832f, 0.000000f, 1.634830f, 6.798283f, 
	0.000000f, 1.267211f, 6.951271f, 0.000000f, 0.880942f, 7.006386f, 0.000000f, 0.491837f, 6.963348f, 0.000000f, 0.115825f, 6.822663f, 0.000000f, -0.231699f, 6.585835f, 0.000000f, -0.536508f, 6.256096f, 0.000000f, -0.786122f, 5.839472f, 0.000000f, -0.970319f, 5.345869f, 
	0.000000f, -1.081555f, 4.789821f, 0.000000f, -1.115262f, 4.190497f, 0.000000f, -1.070034f, 3.570651f, 0.000000f, -0.947668f, 2.954389f, 0.000000f, -0.753076f, 2.363954f, 0.000000f, -0.494056f, 1.816068f, 0.000000f, -0.180945f, 1.318688f, 0.000000f, 0.173828f, 0.869130f, 
	0.000000f, 0.556266f, 0.454306f, 0.000000f, 0.951382f, 0.053298f, 0.000000f, 1.343786f, -0.358178f, 0.000000f, 1.718285f, -0.802469f, 0.000000f, 2.060445f, -1.295167f, 0.000000f, 2.357123f, -1.841933f, 0.000000f, 2.596952f, -2.437589f, 0.000000f, 2.770757f, -3.067433f, 
	0.000000f, 2.871894f, -3.710153f, 0.000000f, 2.896503f, -4.341445f, 0.000000f, 2.843656f, -4.937447f, 0.000000f, 2.715392f, -5.477365f, 0.000000f, 2.516648f, -5.944986f, 0.000000f, 2.255062f, -6.329090f, 0.000000f, 1.940688f, -6.622950f, 0.000000f, 1.585608f, -6.823258f, 
	0.000000f, 1.203467f, -6.928858f, 0.000000f, 0.808951f, -6.939608f, 0.000000f, 0.417221f, -6.855692f, 0.000000f, 0.043330f, -6.677515f, 0.000000f, -0.298352f, -6.406212f, 0.000000f, -0.594696f, -6.044653f, 0.000000f, -0.834313f, -5.598682f, 0.000000f, -1.007993f, -5.078264f, 
	0.000000f, -1.109053f, -4.498192f, 0.000000f, -1.135694f, -3.864655f, 0.000000f, -1.088147f, -3.201942f, 0.000000f, -0.967038f, -2.543253f, 0.000000f, -0.775831f, -1.911750f, 0.000000f, -0.520616f, -1.331681f, 0.000000f, -0.209799f, -0.818895f, 0.000000f, 0.144379f, -0.368948f, 
	0.000000f, 0.546153f, -0.013604f, 0.000000f, 0.964475f, 0.304307f
};

const float tfx__path_preset_fly_path[276] = {
	-13.453751f, -0.114839f, 0.810795f, -11.865257f, 0.000000f, 0.281245f, -10.098850f, 0.000000f, 0.000000f, -9.063751f, 0.000000f, 0.000000f, -8.028650f, 0.000000f, 0.000000f, -6.993552f, 0.000000f, 0.000000f, -5.958451f, 0.000000f, 0.000000f, -5.059327f, 0.124914f, 0.497396f, 
	-4.160202f, 0.249828f, 0.994793f, -3.261076f, 0.374742f, 1.492190f, -2.361951f, 0.499656f, 1.989586f, -2.155735f, 0.367824f, 2.995332f, -1.949517f, 0.235992f, 4.001080f, -1.743299f, 0.104160f, 5.006827f, -1.537082f, -0.027672f, 6.012574f, -1.330865f, -0.159505f, 7.018320f, 
	-1.124648f, -0.291337f, 8.024067f, -0.918430f, -0.423169f, 9.029815f, 0.065629f, -0.260775f, 9.306737f, 1.049687f, -0.098382f, 9.583660f, 2.033750f, 0.064013f, 9.860583f, 3.017809f, 0.226407f, 10.137506f, 4.001871f, 0.388801f, 10.414429f, 4.863249f, 0.141254f, 9.896571f, 
	5.724630f, -0.106293f, 9.378711f, 6.586012f, -0.353840f, 8.860853f, 7.447392f, -0.601387f, 8.342998f, 8.308767f, -0.848934f, 7.825137f, 9.170145f, -1.096480f, 7.307280f, 9.054326f, -1.201880f, 6.284093f, 8.938505f, -1.307280f, 5.260907f, 8.822686f, -1.412680f, 4.237725f, 
	8.706867f, -1.518079f, 3.214543f, 8.591048f, -1.623479f, 2.191361f, 8.475229f, -1.728878f, 1.168179f, 8.359410f, -1.834278f, 0.144998f, 8.243591f, -1.939677f, -0.878184f, 7.210654f, -1.944792f, -0.811549f, 6.177718f, -1.949906f, -0.744915f, 5.144782f, -1.955021f, -0.678280f, 
	4.111845f, -1.960136f, -0.611645f, 3.427018f, -1.633621f, 0.092504f, 2.742191f, -1.307106f, 0.796652f, 2.057363f, -0.980592f, 1.500800f, 1.372537f, -0.654077f, 2.204949f, 0.687710f, -0.327562f, 2.909097f, 0.002882f, -0.001048f, 3.613246f, -0.681942f, 0.325466f, 4.317392f, 
	-1.366772f, 0.651982f, 5.021543f, -2.051598f, 0.978495f, 5.725689f, -2.736426f, 1.305011f, 6.429838f, -3.726558f, 1.242576f, 6.725073f, -4.716691f, 1.180140f, 7.020308f, -5.706825f, 1.117707f, 7.315540f, -5.880612f, 1.125261f, 6.295168f, -6.054396f, 1.132815f, 5.274794f, 
	-6.228182f, 1.140369f, 4.254415f, -6.401966f, 1.147923f, 3.234039f, -6.575748f, 1.155478f, 2.213663f, -6.749534f, 1.163033f, 1.193282f, -7.327647f, 0.776775f, 0.426466f, -7.905760f, 0.390515f, -0.340355f, -8.483875f, 0.004254f, -1.107171f, -9.061987f, -0.382006f, -1.873988f, 
	-8.926970f, -0.285420f, -2.895683f, -8.791956f, -0.188834f, -3.917377f, -8.656939f, -0.092248f, -4.939072f, -8.521921f, 0.004338f, -5.960767f, -8.386904f, 0.100924f, -6.982462f, -9.402067f, 0.069902f, -6.782714f, -10.417231f, 0.038879f, -6.582964f, -11.432394f, 0.007856f, -6.383214f, 
	-12.447557f, -0.023168f, -6.183463f, -13.462721f, -0.054190f, -5.983714f, -14.296976f, -0.082278f, -5.371631f, -15.131229f, -0.110365f, -4.759547f, -15.965483f, -0.138453f, -4.147460f, -16.799740f, -0.166540f, -3.535377f, -17.633997f, -0.194626f, -2.923287f, -18.468250f, -0.222714f, -2.311207f, 
	-18.467600f, -0.210803f, -1.276187f, -18.466948f, -0.198893f, -0.241166f, -18.466297f, -0.186982f, 0.793854f, -18.465647f, -0.175071f, 1.828873f, -18.464996f, -0.163160f, 2.863894f, -17.505991f, -0.167634f, 2.474413f, -16.546984f, -0.172109f, 2.084929f, -15.587976f, -0.176584f, 1.695447f, 
	-14.628969f, -0.181058f, 1.305965f, -13.453751f, -0.114839f, 0.810795f, -11.865257f, 0.000000f, 0.281245f, -10.098850f, 0.000000f, 0.000000f
};

const float tfx__path_preset_meander[99] = {
	-1.130700f, 0.885696f, -0.573026f, -0.671597f, 1.094656f, -0.472017f, -0.286400f, 1.344134f, -0.269407f, 0.032087f, 1.618764f, 0.006753f, 0.319323f, 1.904248f, 0.315902f, 0.636071f, 2.184167f, 0.600827f, 1.006661f, 2.446089f, 0.831720f, 1.432142f, 2.665816f, 1.000588f, 
	1.901490f, 2.827921f, 1.105987f, 2.396248f, 2.934872f, 1.156823f, 2.902027f, 2.996876f, 1.170794f, 3.411440f, 3.026704f, 1.169021f, 3.921411f, 3.038018f, 1.175556f, 4.428101f, 3.046695f, 1.221766f, 4.918196f, 3.070997f, 1.346873f, 5.363026f, 3.125611f, 1.580408f, 
	5.747606f, 3.207853f, 1.902898f, 6.088867f, 3.304912f, 2.269241f, 6.413656f, 3.406392f, 2.648317f, 6.748459f, 3.503600f, 3.019661f, 7.107994f, 3.580318f, 3.370543f, 7.414164f, 3.636668f, 3.768565f, 7.636506f, 3.696107f, 4.224109f, 7.827977f, 3.757652f, 4.692949f, 
	8.023890f, 3.829451f, 5.156253f, 8.224380f, 3.926459f, 5.613540f, 8.394526f, 4.062737f, 6.082202f, 8.514643f, 4.224124f, 6.542165f, 8.589557f, 4.406023f, 7.016800f, 8.625130f, 4.599983f, 7.492012f, 8.639706f, 4.805804f, 7.967689f, 8.698837f, 5.031759f, 8.419838f, 
	8.850214f, 5.274874f, 8.810685f
};


//-----------------------------------------------------------
//Section: String_Buffers
//-----------------------------------------------------------

int tfx_FormatString(char *buf, size_t buf_size, const char *fmt, va_list args);

#ifdef __cplusplus

//Very simple string builder for short stack based strings
template<size_t N>
struct tfx_str_t {
	char data[N];
	static constexpr tfxU32 capacity = N;
	tfxU32 current_size;

	inline tfx_str_t() : current_size(0) { memset(data, '\0', N); }
	inline tfx_str_t(const char *text) : current_size(0) {
		size_t text_len = strlen(text);
		TFX_ASSERT(text_len < capacity); //String is too big for the buffer size allowed
		memset(data, '\0', N);
		tfx__strcpy(data, N, text);
		current_size = (tfxU32)text_len + 1;
	}

	inline bool            empty() { return current_size == 0; }
	inline char &operator[](tfxU32 i) { TFX_ASSERT(i < current_size); return data[i]; }
	inline const char &operator[](tfxU32 i) const { TFX_ASSERT(i < current_size); return data[i]; }

	inline void         Clear() { current_size = 0; memset(data, '\0', N); }
	inline char *begin() { return data; }
	inline const char *begin() const { return data; }
	inline char *end() { return data + current_size; }
	inline const char *end() const { return data + current_size; }
	inline char			back() { TFX_ASSERT(current_size > 0); return data[current_size - 1]; }
	inline const char	back() const { TFX_ASSERT(current_size > 0); return data[current_size - 1]; }
	inline void         pop() { TFX_ASSERT(current_size > 0); current_size--; }
	inline void         push_back(const char v) { TFX_ASSERT(current_size < capacity); data[current_size] = char(v); current_size++; }

	inline bool operator==(const char *string) { return !strcmp(string, data); }
	inline bool operator==(const tfx_str_t string) { return !strcmp(data, string.c_str()); }
	inline bool operator!=(const char *string) { return strcmp(string, data); }
	inline bool operator!=(const tfx_str_t string) { return strcmp(data, string.c_str()); }
	inline const char *c_str() const { return data; }
	int Find(const char *needle) {
		tfx_str_t compare = needle;
		tfx_str_t lower = Lower();
		compare = compare.Lower();
		if (compare.Length() > Length()) return -1;
		tfxU32 pos = 0;
		while (compare.Length() + pos <= Length()) {
			if (strncmp(lower.data + pos, compare.data, compare.Length()) == 0) {
				return pos;
			}
			++pos;
		}
		return -1;
	}
	tfx_str_t Lower() {
		tfx_str_t convert = *this;
		for (auto &c : convert) {
			c = tolower(c);
		}
		return convert;
	}
	inline tfxU32 Length() const { return current_size ? current_size - 1 : 0; }
	void AddLine(const char *format, ...) {
		if (!current_size) {
			NullTerminate();
		}
		va_list args;
		va_start(args, format);
		Appendv(format, args);
		va_end(args);
		Append('\n');
	}
	void Set(const char *text) { size_t len = strlen(text); TFX_ASSERT(len < capacity - 1); tfx__strcpy(data, N, text); current_size = (tfxU32)len; NullTerminate(); };
	void Setf(const char *format, ...) {
		Clear();
		va_list args;
		va_start(args, format);

		va_list args_copy;
		va_copy(args_copy, args);

		int len = tfx_FormatString(NULL, 0, format, args);         // FIXME-OPT: could do a first pass write attempt, likely successful on first pass.
		if (len <= 0)
		{
			va_end(args_copy);
			return;
		}

		const int write_off = (current_size != 0) ? current_size : 1;
		TFX_ASSERT(write_off + (tfxU32)len < capacity);	//Trying to write outside of buffer space, string too small!
		tfx_FormatString(&data[write_off - 1], (size_t)len + 1, format, args_copy);
		va_end(args_copy);

		va_end(args);
		current_size = len + 1;
	}
	void Appendf(const char *format, ...) {
		va_list args;
		va_start(args, format);

		va_list args_copy;
		va_copy(args_copy, args);

		int len = tfx_FormatString(NULL, 0, format, args);         // FIXME-OPT: could do a first pass write attempt, likely successful on first pass.
		if (len <= 0)
		{
			va_end(args_copy);
			return;
		}

		const int write_off = (current_size != 0) ? current_size : 1;
		TFX_ASSERT(write_off + (tfxU32)len < capacity);	//Trying to write outside of buffer space, string too small!
		tfx_FormatString(&data[write_off - 1], (size_t)len + 1, format, args_copy);
		va_end(args_copy);

		va_end(args);
		current_size += len;
	}
	void Appendv(const char *format, va_list args) {
		va_list args_copy;
		va_copy(args_copy, args);

		int len = tfx_FormatString(NULL, 0, format, args);         // FIXME-OPT: could do a first pass write attempt, likely successful on first pass.
		if (len <= 0)
		{
			va_end(args_copy);
			return;
		}

		const int write_off = (current_size != 0) ? current_size : 1;
		TFX_ASSERT(write_off + (tfxU32)len < capacity);	//Trying to write outside of buffer space, string too small!
		tfx_FormatString(&data[write_off - 1], (size_t)len + 1, format, args_copy);

		va_end(args_copy);
		current_size += len;
	}
	inline void Append(char c) { if (current_size) { pop(); } push_back(c); NullTerminate(); }
	inline void Trim(char c = ' ') { if (!Length()) return; if (back() == 0) pop(); while (back() == c && current_size) { pop(); } NullTerminate(); }
	inline void TrimToZero() { if (current_size < capacity) { memset(data + current_size, '\0', capacity - current_size); } }
	inline void SanitizeLineFeeds() { if (current_size > 1) { while (current_size > 1 && (back() == '\n' || back() == '\r' || back() == '\0')) { pop(); if (current_size <= 1) { break; } } NullTerminate(); } }
	inline void NullTerminate() { push_back('\0'); }
} TFX_PACKED_STRUCT;

#define tfx_str16_t tfx_str_t<16>
#define tfx_str32_t tfx_str_t<32>
#define tfx_str64_t tfx_str_t<64>
#define tfx_str128_t tfx_str_t<128>
#define tfx_str256_t tfx_str_t<256>
#define tfx_str512_t tfx_str_t<512>


//-----------------------------------------------------------
//Containers_and_Memory
//-----------------------------------------------------------

#else

typedef struct tfx_vector_s {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 volatile locked;
	tfxU32 alignment;
	void *data;
} tfx_vector_t;

#endif

#ifdef __cplusplus

//Storage
//Credit to ocornut https://github.com/ocornut for tfxvec although it's quite a lot different now.
//std::vector replacement with some extra stuff and tweaks specific to TimelineFX
template<typename T>
struct tfx_vector_t {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 volatile locked;
	tfxU32 alignment;
	T *data;

	// Provide standard typedefs but we don't use them ourselves.
	typedef T value_type;
	typedef value_type *iterator;
	typedef const value_type *const_iterator;

	//An empty vector's data can be NULL, and memcpy from or to NULL is undefined even for 0 bytes
	inline					tfx_vector_t(const tfx_vector_t<T> &src) { locked = false; current_size = capacity = alignment = 0; data = nullptr; resize(src.current_size); if (current_size) memcpy((void *)data, (const void *)src.data, (size_t)current_size * sizeof(T)); }
	inline					tfx_vector_t() : current_size(0), capacity(0), locked(0), alignment(0), data(nullptr) {}
	//inline				tfx_vector_t<T> &operator=(const tfx_vector_t<T> &src) { TFX_ASSERT(0); return *this; }	//Use copy instead. 
	inline					~tfx_vector_t() { TFX_ASSERT(data == nullptr); } //You must manually free containers! Call the_containter.free();

	inline void				init() { locked = false; current_size = capacity = alignment = 0; data = nullptr; }
	inline bool				empty() { return current_size == 0; }
	inline bool				full() { return current_size == capacity; }
	inline tfxU32			size() { return current_size; }
	inline const tfxU32		size() const { return current_size; }
	inline tfxU32			size_in_bytes() { return current_size * sizeof(T); }
	inline const tfxU32		size_in_bytes() const { return current_size * sizeof(T); }
	inline T &operator[](tfxU32 i) { TFX_ASSERT(i < current_size); return data[i]; }
	inline const T &operator[](tfxU32 i) const { TFX_ASSERT(i < current_size); return data[i]; }

	inline void				free() { if (data) { current_size = capacity = 0; tfxFREE(data); data = nullptr; } }
	inline void				clear() { if (data) { current_size = 0; } }
	inline T *begin() { return data; }
	inline const T *begin() const { return data; }
	inline T *end() { return data + current_size; }
	inline const T *end() const { return data + current_size; }
	inline T &front() { TFX_ASSERT(current_size > 0); return data[0]; }
	inline const T &front() const { TFX_ASSERT(current_size > 0); return data[0]; }
	inline T &back() { TFX_ASSERT(current_size > 0); return data[current_size - 1]; }
	inline const T &back() const { TFX_ASSERT(current_size > 0); return data[current_size - 1]; }
	inline T &parent() { TFX_ASSERT(current_size > 1); return data[current_size - 2]; }
	inline const T &parent() const { TFX_ASSERT(current_size > 1); return data[current_size - 2]; }
	inline void				copy(const tfx_vector_t<T> &src) { clear(); resize(src.current_size); if (current_size) memcpy((void *)data, (const void *)src.data, (size_t)current_size * sizeof(T)); }
	inline tfxU32			_grow_capacity(tfxU32 sz) const { tfxU32 new_capacity = capacity ? (capacity + capacity / 2) : 8; return new_capacity > sz ? new_capacity : sz; }
	inline void				resize(tfxU32 new_size) { if (new_size > capacity) reserve(_grow_capacity(new_size)); current_size = new_size; }
	inline void				resize(tfxU32 new_size, const T &v) { if (new_size > capacity) reserve(_grow_capacity(new_size)); if (new_size > current_size) for (tfxU32 n = current_size; n < new_size; n++) memcpy((void *)&data[n], (const void *)&v, sizeof(v)); current_size = new_size; }
	inline void				shrink(tfxU32 new_size) { TFX_ASSERT(new_size <= current_size); current_size = new_size; }
	inline void				set_alignment(tfxU32 align_to) { TFX_ASSERT(0 == (align_to & (align_to - 1)) && "must align to a power of two"); alignment = align_to; }
	inline void				reserve(tfxU32 new_capacity) {
		if (new_capacity <= capacity)
			return;
		T *new_data;
		// Honour both an explicitly requested alignment and the element type's natural
		// alignment. Over-aligned types (anything embedding a 16 byte SIMD member, such as
		// tfx_graph_t) must go through the aligned allocator: the plain allocator only
		// guarantees tfx__MEMORY_ALIGNMENT (8 on 64 bit), which leaves those elements
		// misaligned and faults on the aligned SIMD moves the compiler emits in optimised
		// builds. Falling back to alignof(T) also means containers that never called
		// set_alignment (and the copy constructor, which resets alignment to 0) stay safe.
		tfxU32 required_alignment = alignment > (tfxU32)alignof(T) ? alignment : (tfxU32)alignof(T);
		if (required_alignment > (tfxU32)tfx__MEMORY_ALIGNMENT) {
			new_data = (T *)tfxALLOCATE_ALIGNED((size_t)new_capacity * sizeof(T), required_alignment);
		} else {
			new_data = (T *)tfxALLOCATE((size_t)new_capacity * sizeof(T));
		}
		TFX_ASSERT(new_data);    //Unable to allocate memory. todo: better handling
		if (data) {
			memcpy((void *)new_data, (const void *)data, (size_t)current_size * sizeof(T));
			tfxFREE(data);
		}
		data = new_data;
		capacity = new_capacity;
	}

	inline tfxU32        locked_push_back(const T &v) {
		while (tfx__compare_and_exchange((tfx_thread_access volatile *)&locked, 1, 0) != 0);
		if (current_size == capacity) {
			reserve(_grow_capacity(current_size + 1));
		}
		memcpy((void *)&data[current_size], (const void *)&v, sizeof(T));
		tfxU32 index = current_size++;
		tfx__store_release((tfx_thread_access volatile *)&locked, 0);
		return index;
	}
	inline T &push_back(const T &v) {
		if (current_size == capacity) {
			reserve(_grow_capacity(current_size + 1));
		}
		memcpy((void *)&data[current_size], (const void *)&v, sizeof(T));
		current_size++;
		return data[current_size - 1];
	}
	inline T &push_back_copy(const T &v) {
		if (current_size == capacity) {
			reserve(_grow_capacity(current_size + 1));
		}
		memcpy((void *)&data[current_size], (const void *)&v, sizeof(v));
		current_size++; 
		return data[current_size - 1];
	}
	inline T &next() {
		return push_back(T());
	}
	inline void				zero() { TFX_ASSERT(capacity > 0); memset((void *)data, 0, capacity * sizeof(T)); }
	inline void				pop() { TFX_ASSERT(current_size > 0); current_size--; }
	inline T &pop_back() { TFX_ASSERT(current_size > 0); current_size--; return data[current_size]; }
	inline void				push_front(const T &v) { if (current_size == 0) push_back(v); else insert(data, v); }
	inline T *erase(const T *it) { TFX_ASSERT(it >= data && it < data + current_size); const ptrdiff_t off = it - data; memmove((void *)(data + off), (const void *)(data + off + 1), ((size_t)current_size - (size_t)off - 1) * sizeof(T)); current_size--; return data + off; }
	inline T				pop_front() { TFX_ASSERT(current_size > 0); T front = data[0]; erase(data); return front; }
	inline T *erase(const T *it, const T *it_last) { TFX_ASSERT(it >= data && it < data + current_size && it_last > it && it_last <= data + current_size); const ptrdiff_t count = it_last - it; const ptrdiff_t off = it - data; memmove((void *)(data + off), (const void *)(data + off + count), ((size_t)current_size - (size_t)off - count) * sizeof(T)); current_size -= (tfxU32)count; return data + off; }
	inline T *erase_unsorted(const T *it) { TFX_ASSERT(it >= data && it < data + current_size);  const ptrdiff_t off = it - data; if (it < data + current_size - 1) memcpy((void *)(data + off), (const void *)(data + current_size - 1), sizeof(T)); current_size--; return data + off; }
	inline T *insert(const T *it, const T &v) { TFX_ASSERT(it >= data && it <= data + current_size); const ptrdiff_t off = it - data; if (current_size == capacity) reserve(_grow_capacity(current_size + 1)); if (off < (ptrdiff_t)current_size) memmove((void *)(data + off + 1), (const void *)(data + off), ((size_t)current_size - (size_t)off) * sizeof(T)); memcpy((void *)(data + off), (const void *)&v, sizeof(T)); current_size++; return data + off; }
	inline T *insert_after(const T *it, const T &v) { TFX_ASSERT(it >= data && it <= data + current_size); const ptrdiff_t off = (it + 1) - data; if (current_size == capacity) reserve(_grow_capacity(current_size + 1)); if (off < (ptrdiff_t)current_size) memmove((void *)(data + off + 1), (const void *)(data + off), ((size_t)current_size - (size_t)off) * sizeof(T)); memcpy((void *)(data + off), (const void *)&v, sizeof(T)); current_size++; return data + off; }
	inline T *find(const T &v) { T *_data = data;  const T *data_end = data + current_size; while (_data < data_end) if (*_data == v) break; else ++_data; return _data; }
	inline const T *find(const T &v) const { const T *_data = data;  const T *data_end = data + current_size; while (_data < data_end) if (*_data == v) break; else ++_data; return _data; }
	inline bool				find_erase(const T &v) { const T *it = find(v); if (it < data + current_size) { erase(it); return true; } return false; }
	inline tfxU32			index_from_ptr(const T *it) const { TFX_ASSERT(it >= data && it < data + current_size); const ptrdiff_t off = it - data; return (tfxU32)off; }
};

#define tfxCastBuffer(type, buffer) static_cast<type*>(buffer->data)
#define tfxCastBufferRef(type, buffer) static_cast<type*>(buffer.data)

#else

#define tfxCastBuffer(type, buffer) (type*)buffer->data
#define tfxCastBufferRef(type, buffer) (type*)buffer.data

#endif

//Used in tfx_soa_buffer_t to store pointers to arrays inside a struct of arrays
typedef struct tfx_soa_data_s {
	void *ptr;				//A pointer to the array in the struct
	size_t offset;			//The offset to the memory location in the buffer where the array starts
	size_t unit_size;		//The size of each data type in the array
}tfx_soa_data_t;

//A buffer designed to contain structs of arrays. If the arrays need to grow then a new memory block is made and all copied over
//together. All arrays in the struct will be the same capacity but can all have different unit sizes/types.
//In order to use this you need to first prepare the buffer by calling tfx__add_struct_array for each struct member of the SoA you're setting up. 
//All members must be of the same struct.
//Then call tfx__finish_soa_buffer_setup to create the memory for the struct of arrays with an initial reserve amount.
typedef struct tfx_soa_buffer_s {
	size_t current_arena_size;				//The current size of the arena that contains all the arrays
	size_t struct_size;						//The size of the struct (each member unit size added up)
	tfxU32 current_size;					//current size of each array
	tfxU32 start_index;						//Start index if you're using the buffer as a ring buffer
	tfxU32 last_bump;						//the amount the the start index was bumped by the last time tfx__bump_soa_buffer was called
	tfxU32 capacity;						//capacity of each array
	tfxU32 block_size;						//Keep the capacity to the nearest block size
	tfxU32 buffer_amount;					//Specify an amount of extra space there should be in addition to the max capacity. This is so that in a ring buffer if you want to align to the nearest block_size amount you
											//can avoid looping over data twice once at the beginning and again at the end
	tfxU32 alignment;						//The alignment of the memory. If you're planning on using simd for the memory, then 16 will be necessary.
#ifdef __cplusplus
	tfx_vector_t<tfx_soa_data_t> array_ptrs;    //Container for all the pointers into the arena
#else
	tfx_vector_t array_ptrs;    //Container for all the pointers into the arena
#endif
	void *struct_of_arrays;					//Pointer to the struct of arrays. Important that this is a stable pointer! Set with tfx__finish_soa_buffer_setup
	void *data;								//Pointer to the area in memory that contains all of the array data    
}tfx_soa_buffer_t;

#ifdef __cplusplus

//This simple container struct was created for storing instance_data in the effect manager. I didn't want this templated because either 2d or 3d instance_data could be used so
//I wanted to cast as needed when writing and using the sprite data. See simple cast macros above tfxCastBuffer and tfxCastBufferRef. However, now that 2d/3d effects are now unified
//can probably just delete this and use a tfx_vector_t container instead.
struct tfx_buffer_t {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 struct_size;
	tfxU32 alignment;
	void *data;

	inline				tfx_buffer_t() { struct_size = current_size = capacity = alignment = 0; data = nullptr; }
	inline void         free() { if (data) { current_size = capacity = alignment = 0; tfxFREE(data); data = nullptr; } }
	inline void         clear() { if (data) { current_size = 0; } }
	inline void			reserve(tfxU32 new_capacity) {
		TFX_ASSERT(struct_size);	//Must assign a value to struct size
		if (new_capacity <= capacity) return;
		void *new_data;
		if (alignment != 0) {
			new_data = tfxALLOCATE_ALIGNED((size_t)new_capacity * struct_size, alignment);
		} else {
			new_data = tfxREALLOCATE(data, (size_t)new_capacity * struct_size);
		}
		TFX_ASSERT(new_data);    //Unable to allocate memory. todo: better handling
		if (data) {
			memcpy(new_data, data, (size_t)current_size * struct_size);
			tfxFREE(data);
		}
		data = new_data;
		capacity = new_capacity;
	}
	inline tfxU32       _grow_capacity(tfxU32 size) const { tfxU32 new_capacity = capacity ? (capacity + capacity / 2) : 8; return new_capacity > size ? new_capacity : size; }
	inline void         add_space(tfxU32 extra_size) { if (current_size + extra_size > capacity) reserve(_grow_capacity(current_size + extra_size)); current_size += extra_size; }
	inline void         resize(tfxU32 new_size) { if (new_size > capacity) reserve(_grow_capacity(new_size)); current_size = new_size; }
	inline tfxU32		size_in_bytes() { return current_size * struct_size; }
	inline const tfxU32	size_in_bytes() const { return current_size * struct_size; }
};

tfxINTERNAL inline tfx_buffer_t tfxCreateBuffer(tfxU32 struct_size, tfxU32 alignment) {
	tfx_buffer_t buffer;
	buffer.struct_size = struct_size;
	buffer.alignment = alignment;
	return buffer;
}

tfxINTERNAL inline void tfxReconfigureBuffer(tfx_buffer_t *buffer, size_t new_struct_size) {
	if ((tfxU32)new_struct_size == buffer->struct_size) return;
	tfxU32 size_in_bytes = buffer->capacity * buffer->struct_size;
	tfxU32 new_capacity = size_in_bytes / (tfxU32)new_struct_size;
	buffer->capacity = new_capacity;
	buffer->struct_size = (tfxU32)new_struct_size;
}

//Simple storage map for storing things by key/pair. The data will be in order that you add items, but the map will be in key order so just do a foreach on the data
//and use At() to retrieve data items by name use [] overload to fetch by index if you have that.
//Should not be used to constantly insert/remove things every frame, it's designed for setting up lists and fetching values in loops (by index preferably), and modifying based on user interaction or setting up new situation.
//Note that if you reference things by index and you then remove something then that index may not be valid anymore so you would need to keep checks on that.
//Not sure how efficient a hash lookup with this is, could probably be better, but isn't used much at all in any realtime particle updating.
template<typename T>
struct tfx_storage_map_t {
	struct pair {
		tfxKey key;
		tfxU32 index;
		pair(tfxKey k, tfxU32 i) : key(k), index(i) {}
	};

	tfx_hasher_t hasher;
	tfx_vector_t<pair> map;
	tfx_vector_t<T> data;
	tfxU32 iterator_index;
	tfxU32 last_insert_index;

	tfx_storage_map_t() {}

	inline void init() { map.init(); data.init(); iterator_index = 0; }

	inline void reserve(tfxU32 size) {
		if (size > data.capacity) {
			map.reserve(size);
			data.reserve(size);
		}
	}

	//Insert a new T value into the storage
	inline tfxKey Insert(const char *name, const T &value) {
		tfxKey key = tfx_Hash(&hasher, name, strlen(name), 0);
		SetIndex(key, value);
		return key;
	}

	//Insert a new T value into the storage
	inline T &InsertWithLength(const char *name, tfxU32 length, const T &value) {
		tfxKey key = tfx_Hash(&hasher, name, length, 0);
		return SetIndex(key, value);
	}

	//Insert a new T value into the storage
	inline T &Insert(tfxKey key, const T &value) {
		return SetIndex(key, value);
	}

	//Insert a new T value into the storage
	inline T &InsertByInt(int name, const T &value) {
		tfxKey key = name;
		return SetIndex(key, value);
	}

	inline void Clear() {
		data.clear();
		map.clear();
	}

	inline tfxKey MakeKey(const char *name) {
		return tfx_Hash(&hasher, name, strlen(name), 0);
	}

	inline void FreeAll() {
		data.free();
		map.free();
	}

	inline tfxU32 Size() {
		return data.current_size;
	}

	inline tfxU32 LastIndex() {
		return data.current_size - 1;
	}

	inline bool ValidIndex(tfxU32 index) {
		return index < data.current_size;
	}

	inline bool ValidName(const char *name, tfxU32 length = 0) {
		TFX_ASSERT(name);    //Can't search for anything that's null
		return GetIndex(name, length) > -1;
	}

	inline bool ValidKey(tfxKey key) {
		return GetIndex(key) > -1;
	}


	//Remove an item from the data. Slow function, 2 memmoves and then the map has to be iterated and indexes reduced by one
	//to re-align them
	inline void Remove(const char *name) {
		tfxKey key = tfx_Hash(&hasher, name, strlen(name), 0);
		pair *it = LowerBound(key);
		tfxU32 index = it->index;
		T *list_it = &data[index];
		map.erase(it);
		data.erase(list_it);
		for (auto &p : map) {
			if (p.index < index) continue;
			p.index--;
		}
	}

	//Remove an item from the data. Slow function, 2 memmoves and then the map has to be iterated and indexes reduced by one
	//to re-align them
	inline void Remove(const tfxKey &key) {
		pair *it = LowerBound(key);
		tfxU32 index = it->index;
		T *list_it = &data[index];
		map.erase(it);
		data.erase(list_it);
		for (auto &p : map) {
			if (p.index < index) continue;
			p.index--;
		}
	}

	//Moves an item to a new key without touching data, so pointers into it stay valid. False if old_key is missing or new_key is taken.
	inline bool Rekey(tfxKey old_key, tfxKey new_key) {
		pair *it = LowerBound(old_key);
		if (it == map.end() || it->key != old_key) {
			return false;
		}
		pair *taken = LowerBound(new_key);
		if (taken != map.end() && taken->key == new_key) {
			return false;
		}
		tfxU32 index = it->index;
		map.erase(it);
		map.insert(LowerBound(new_key), pair(new_key, index));
		return true;
	}


	inline T &At(const char *name) {
		int index = GetIndex(name);
		TFX_ASSERT(index > -1);                        //Key was not found
		return data[index];
	}

	inline T *AtPtr(const char *name) {
		int index = GetIndex(name);
		return index != -1 ? &data[index] : nullptr;
	}

	inline T *AtPtr(tfxKey key) {
		int index = GetIndex(key);
		return index != -1 ? &data[index] : nullptr;
	}

	inline T &AtInt(int name) {
		int index = GetIntIndex(name);
		TFX_ASSERT(index > -1);                        //Key was not found
		return data[index];
	}

	inline T &At(tfxKey key) {
		int index = GetIndex(key);
		TFX_ASSERT(index > -1);                        //Key was not found
		return data[index];
	}

	inline T &operator[](const tfxU32 index) {
		TFX_ASSERT(index < data.current_size);        //Index was out of range
		return data[index];
	}

	T &SetIndex(tfxKey key, const T &value) {
		pair *it = LowerBound(key);
		if (it == map.end() || it->key != key)
		{
			data.push_back(value);
			map.insert(it, pair(key, data.current_size - 1));
			last_insert_index = data.current_size - 1;
			return data.back();
		}
		last_insert_index = it->index;
		data[it->index] = value;
		return data[it->index];
	}

	int GetIndex(const char *name, tfxU32 length = 0) {
		tfxKey key = tfx_Hash(&hasher, name, length ? length : strlen(name), 0);
		pair *it = LowerBound(key);
		if (it == map.end() || it->key != key)
			return -1;
		return it->index;
	}

	int GetIntIndex(int name) {
		tfxKey key = name;
		pair *it = LowerBound(key);
		if (it == map.end() || it->key != key)
			return -1;
		return it->index;
	}

	int GetIndex(tfxKey key) {
		pair *it = LowerBound(key);
		if (it == map.end() || it->key != key)
			return -1;
		return it->index;
	}

	pair *LowerBound(tfxKey key)
	{
		tfx_storage_map_t::pair *first = map.data;
		tfx_storage_map_t::pair *last = map.data + map.current_size;
		size_t count = (size_t)(last - first);
		while (count > 0)
		{
			size_t count2 = count >> 1;
			tfx_storage_map_t::pair *mid = first + count2;
			if (mid->key < key)
			{
				first = ++mid;
				count -= count2 + 1;
			} else
			{
				count = count2;
			}
		}
		return first;
	}

	T *next_item() {
		T *item = nullptr;
		if (iterator_index < data.current_size) {
			item = &data[iterator_index];
			iterator_index++;
		} else {
			iterator_index = 0;
		}
		return item;
	}

	void reset_iterator() {
		iterator_index = 0;
	}

};

#define tfxKilobyte(Value) ((Value)*1024LL)
#define tfxMegabyte(Value) (tfxKilobyte(Value)*1024LL)

#ifndef tfxSTACK_SIZE
#define tfxSTACK_SIZE tfxMegabyte(2)
#endif

#ifndef tfxMT_STACK_SIZE
#define tfxMT_STACK_SIZE tfxMegabyte(4)
#endif

//Note this doesn't free the data memory, call tfx__free_soa_buffer to do that.
inline void tfx__init_soa_buffer(tfx_soa_buffer_t *buffer) {
	buffer->current_arena_size = 0;
	buffer->struct_size = 0;
	buffer->current_size = 0;
	buffer->start_index = 0;
	buffer->last_bump = 0;
	buffer->capacity = 0;
	buffer->alignment = 4;
	buffer->block_size = tfxDataWidth;
	buffer->buffer_amount = 0;
	buffer->struct_of_arrays = nullptr;
	buffer->data = nullptr;
	buffer->array_ptrs.free();
	buffer->array_ptrs.init();
}


//Get the index based on the buffer being a ring buffer
inline tfxU32 tfx__get_circular_index(tfx_soa_buffer_t *buffer, tfxU32 index) {
	return (buffer->start_index + index) % buffer->capacity;
}


//Add an array to a SoABuffer. parse in the size of the data type and the offset to the member variable within the struct.
//You must add all the member veriables in the struct before calling tfx__finish_soa_buffer_setup
inline void tfx__add_struct_array(tfx_soa_buffer_t *buffer, size_t unit_size, size_t offset) {
	tfx_soa_data_t data;
	data.unit_size = unit_size;
	data.offset = offset;
	buffer->array_ptrs.push_back(data);
}

//In order to ensure memory alignment of all arrays in the buffer we need the following function to get the correct amount
//of memory required to contain all the data in the buffer for each array in the struct of arrays.
inline size_t tfx__get_soa_capacity_requirement(tfx_soa_buffer_t *buffer, size_t capacity) {
	size_t size_requirement = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		size_requirement += buffer->array_ptrs[i].unit_size * capacity;
		size_t mod = size_requirement % buffer->alignment;
		size_requirement += mod ? buffer->alignment - mod : 0;
	}
	return size_requirement;
}

//Once you have called tfx__add_struct_array for all your member variables you must call this function in order to 
//set up the memory for all your arrays. One block of memory will be created and all your arrays will be line up
//inside the space
inline void tfx__finish_soa_buffer_setup(tfx_soa_buffer_t *buffer, void *struct_of_arrays, tfxU32 reserve_amount, tfxU32 alignment = 4, tfxU32 buffer_amount = 0) {
	TFX_ASSERT(buffer->data == nullptr && buffer->array_ptrs.current_size > 0);    //Must be an unitialised soa buffer
	TFX_ASSERT(alignment >= 4);        //Alignment must be 4 or greater
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		buffer->struct_size += buffer->array_ptrs[i].unit_size;
	}
	buffer->buffer_amount = buffer_amount;
	//The capacity must exceed buffer_amount, and a reserve such as a 4 node path is below tfxDataWidth under tfxUSEAVX
	reserve_amount = tfxMax(reserve_amount, buffer_amount);
	reserve_amount = (reserve_amount / buffer->block_size + 1) * buffer->block_size;
	buffer->capacity = reserve_amount;
	TFX_ASSERT(buffer->capacity > buffer->buffer_amount);	//buffer_amount must be less than the capacity, reserver more than the buffer_amount
	buffer->alignment = alignment;
	buffer->current_arena_size = tfx__get_soa_capacity_requirement(buffer, reserve_amount);
	buffer->data = tfxALLOCATE_ALIGNED(buffer->current_arena_size, buffer->alignment);
	TFX_ASSERT(buffer->data);    //Unable to allocate memory. Todo: better handling
	memset(buffer->data, 0, buffer->current_arena_size);
	buffer->struct_of_arrays = struct_of_arrays;
	size_t running_offset = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		buffer->array_ptrs[i].ptr = (char *)buffer->data + running_offset;
		memcpy((char *)buffer->struct_of_arrays + buffer->array_ptrs[i].offset, &buffer->array_ptrs[i].ptr, sizeof(void *));
		running_offset += buffer->array_ptrs[i].unit_size * buffer->capacity;
		size_t mod = running_offset % buffer->alignment;
		running_offset += mod ? buffer->alignment - mod : 0;
	}
}

//Call this function to increase the capacity of all the arrays in the buffer. Data that is already in the arrays is preserved if keep_data passed as true (default).
inline bool tfx__grow_soa_arrays(tfx_soa_buffer_t *buffer, tfxU32 new_target_size, bool keep_data = true, bool exact = false) {
	TFX_ASSERT(buffer->capacity);            //buffer must already have a capacity!
	tfxU32 new_capacity = 0;
	new_capacity = new_target_size > buffer->capacity ? new_target_size : buffer->capacity + buffer->capacity / 2;
	new_capacity = exact ? new_capacity : (new_capacity / buffer->block_size + 1) * buffer->block_size;
	void *new_data = tfxALLOCATE_ALIGNED(tfx__get_soa_capacity_requirement(buffer, new_capacity), buffer->alignment);
	TFX_ASSERT(new_data);    //Unable to allocate memory. Todo: better handling
	const bool wrapped = buffer->start_index + buffer->current_size > buffer->capacity;
	size_t running_offset = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		size_t capacity = buffer->capacity * buffer->array_ptrs[i].unit_size;
		size_t start_index = buffer->start_index * buffer->array_ptrs[i].unit_size;
		size_t copied_bytes = 0;
		if (keep_data) {
			//Wrapped when the last row is past the end, including the case where it sits exactly at index 0
			if (wrapped) {
				memcpy((char *)new_data + running_offset, (char *)buffer->array_ptrs[i].ptr + start_index, (size_t)(capacity - start_index));
				memcpy((char *)new_data + (capacity - start_index) + running_offset, (char *)buffer->array_ptrs[i].ptr, (size_t)(start_index));
				copied_bytes = capacity;
			} else {
				memcpy((char *)new_data + running_offset, (char *)buffer->array_ptrs[i].ptr + start_index, (size_t)(capacity - start_index));
				copied_bytes = capacity - start_index;
			}
		}
		memset((char *)new_data + running_offset + copied_bytes, 0, buffer->array_ptrs[i].unit_size * new_capacity - copied_bytes);
		running_offset += buffer->array_ptrs[i].unit_size * new_capacity;
		size_t mod = running_offset % buffer->alignment;
		running_offset += mod ? buffer->alignment - mod : 0;
	}
	void *old_data = buffer->data;

	buffer->data = new_data;
	buffer->capacity = new_capacity;
	buffer->current_arena_size = new_capacity * buffer->struct_size;
	running_offset = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		buffer->array_ptrs[i].ptr = (char *)buffer->data + running_offset;
		memcpy((char *)buffer->struct_of_arrays + buffer->array_ptrs[i].offset, &buffer->array_ptrs[i].ptr, sizeof(void *));
		running_offset += buffer->array_ptrs[i].unit_size * buffer->capacity;
		size_t mod = running_offset % buffer->alignment;
		running_offset += mod ? buffer->alignment - mod : 0;
	}
	tfxFREE(old_data);

	buffer->start_index = 0;

	return true;
}

//Increase current size of a SoA Buffer and grow if necessary.
inline void tfx__resize_soa_buffer(tfx_soa_buffer_t *buffer, tfxU32 new_size) {
	TFX_ASSERT(buffer->data);            //No data allocated in buffer
	if (new_size >= buffer->capacity) {
		tfx__grow_soa_arrays(buffer, new_size);
	}
	buffer->current_size = new_size;
}

//Copy a buffer
inline void tfx__copy_soa_buffer(tfx_soa_buffer_t *dst, tfx_soa_buffer_t *src) {
	memcpy((void *)dst, (const void *)src, sizeof(tfx_soa_buffer_t));
	dst->array_ptrs.init();
	dst->array_ptrs.copy(src->array_ptrs);
}

//Increase current size of a SoA Buffer and grow if necessary. This will not shrink the capacity so if new_size is not bigger than the
//current capacity then nothing will happen
inline void tfx__set_soa_capacity(tfx_soa_buffer_t *buffer, tfxU32 new_size) {
	TFX_ASSERT(buffer->data);            //No data allocated in buffer
	if (new_size > buffer->capacity) {
		tfx__grow_soa_arrays(buffer, new_size, true, true);
	}
}

//Increase current size of a SoA Buffer by 1 and grow if grow is true. Returns the last index.
inline tfxU32 tfx__add_soa_row(tfx_soa_buffer_t *buffer, bool grow = false) {
	TFX_ASSERT(buffer->data);            //No data allocated in buffer
	TFX_ASSERT(buffer->capacity >= buffer->buffer_amount);            //Buffer amount must not be greater than capacity of the buffer
	tfxU32 new_size = ++buffer->current_size;
	if (grow && new_size >= buffer->capacity - buffer->buffer_amount) {
		tfx__grow_soa_arrays(buffer, new_size);
	}
	buffer->current_size = new_size;
	TFX_ASSERT(buffer->current_size <= buffer->capacity);    //Capacity of buffer is exceeded, set grow to true or don't exceed the capacity
	return buffer->current_size - 1;
}

//Increase current size of a SoA Buffer by a specific amount and grow if grow is true. Returns the last index.
//You can also pass in a boolean to know if the buffer had to be increased in size or not. Returns the index where the new rows start.
inline tfxU32 tfx__add_soa_rows_grew(tfx_soa_buffer_t *buffer, tfxU32 amount, bool grow, bool &grew) {
	TFX_ASSERT(buffer->data);            //No data allocated in buffer
	TFX_ASSERT(buffer->capacity >= buffer->buffer_amount);            //Buffer amount must not be greater than capacity of the buffer
	tfxU32 first_new_index = buffer->current_size;
	tfxU32 new_size = buffer->current_size + amount;
	if (grow && new_size >= buffer->capacity - buffer->buffer_amount) {
		grew = tfx__grow_soa_arrays(buffer, new_size);
	}
	buffer->current_size = new_size;
	TFX_ASSERT(buffer->current_size < buffer->capacity);    //Capacity of buffer is exceeded, set grow to true or don't exceed the capacity
	return first_new_index;
}


//tfx__bump_soa_buffer the start index of the SoA buffer (ring buffer usage)
inline void tfx__bump_soa_buffer_amount(tfx_soa_buffer_t *buffer, tfxU32 amount) {
	TFX_ASSERT(buffer->data && buffer->current_size > 0);            //No data allocated in buffer
	if (buffer->current_size == 0)
		return;
	if (amount > buffer->current_size)
		amount = buffer->current_size;
	buffer->start_index += amount;
	buffer->start_index %= buffer->capacity;
	buffer->current_size -= amount;
	buffer->last_bump = amount;
}

//Free the SoA buffer
inline void tfx__free_soa_buffer(tfx_soa_buffer_t *buffer) {
	buffer->current_arena_size = buffer->current_size = buffer->capacity = 0;
	if (buffer->data) {
		tfxFREE(buffer->data);
	}
	buffer->array_ptrs.free();
	tfx__init_soa_buffer(buffer);
}

//Clear the SoA buffer
inline void tfx__clear_soa_buffer(tfx_soa_buffer_t *buffer) {
	buffer->current_size = buffer->start_index = 0;
}

//Trim an SoA buffer to the current size. This is a bit rough and ready and I just created it for trimming compressed sprite data down to size
inline void tfx__trim_soa_buffer(tfx_soa_buffer_t *buffer) {
	if (buffer->current_size == buffer->capacity) {
		return;
	}
	if (buffer->current_size == 0) {
		tfx__free_soa_buffer(buffer);
		return;
	}
	TFX_ASSERT(buffer->current_size < buffer->capacity);
	tfxU32 new_capacity = buffer->current_size + buffer->buffer_amount;
	void *new_data = tfxALLOCATE_ALIGNED(tfx__get_soa_capacity_requirement(buffer, new_capacity), buffer->alignment);
	TFX_ASSERT(new_data);    //Unable to allocate memory. Todo: better handling
	memset(new_data, 0, new_capacity * buffer->struct_size);
	size_t running_offset = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		size_t capacity = new_capacity * buffer->array_ptrs[i].unit_size;
		size_t start_index = buffer->start_index * buffer->array_ptrs[i].unit_size;
		if ((buffer->start_index + buffer->current_size - 1) > buffer->capacity) {
			memcpy((char *)new_data + running_offset, (char *)buffer->array_ptrs[i].ptr + start_index, (size_t)(capacity - start_index));
			memcpy((char *)new_data + (capacity - start_index) + running_offset, (char *)buffer->array_ptrs[i].ptr, (size_t)(start_index));
		} else {
			memcpy((char *)new_data + running_offset, (char *)buffer->array_ptrs[i].ptr + start_index, (size_t)(capacity - start_index));
		}
		running_offset += buffer->array_ptrs[i].unit_size * new_capacity;
		size_t mod = running_offset % buffer->alignment;
		running_offset += mod ? buffer->alignment - mod : 0;

	}
	void *old_data = buffer->data;

	buffer->data = new_data;
	buffer->capacity = new_capacity;
	buffer->current_arena_size = new_capacity * buffer->struct_size;
	running_offset = 0;
	for (tfxU32 i = 0; i != buffer->array_ptrs.current_size; ++i) {
		buffer->array_ptrs[i].ptr = (char *)buffer->data + running_offset;
		memcpy((char *)buffer->struct_of_arrays + buffer->array_ptrs[i].offset, &buffer->array_ptrs[i].ptr, sizeof(void *));
		running_offset += buffer->array_ptrs[i].unit_size * buffer->capacity;
		size_t mod = running_offset % buffer->alignment;
		running_offset += mod ? buffer->alignment - mod : 0;
	}
	tfxFREE(old_data);
}

#define tmpStack(type, name) tfx_vector_t<type> name

template <typename T>
struct tfx_bucket_t {
	tfx_vector_t<T> data;
	tfx_bucket_t *next;
};

template <typename T>
inline tfx_bucket_t<T> *tfxCreateBucket(tfxU32 size) {
	tfx_bucket_t<T> *bucket = (tfx_bucket_t<T>*)tfxALLOCATE(sizeof(tfx_bucket_t<T>));
	bucket->data.data = nullptr;
	bucket->data.current_size = 0;
	bucket->data.capacity = 0;
	bucket->data.locked = 0;
	bucket->data.alignment = 0;
	bucket->data.reserve(size);
	bucket->next = nullptr;
	return bucket;
}

template <typename T>
struct tfx_bucket_array_t {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 size_of_each_bucket;
	tfx_thread_access volatile locked;
	tfx_vector_t<tfx_bucket_t<T> *> bucket_list;

	tfx_bucket_array_t() : current_size(0), capacity(0), size_of_each_bucket(8), locked(0) {}

	inline void			 init() { size_of_each_bucket = 8; current_size = capacity = locked = 0; bucket_list.init(); }
	inline bool          empty() { return current_size == 0; }
	inline tfxU32        size() { return current_size; }
	inline void            free() {
		for (tfx_bucket_t<T> *bucket : bucket_list) {
			bucket->data.free();
			tfxFREE(bucket);
		}
		current_size = capacity = 0;
		bucket_list.free();
	}
	inline T &operator[](tfxU32 i) {
		TFX_ASSERT(i < current_size);        //Index is out of bounds
		tfxU32 bucket_index = i / size_of_each_bucket;
		tfxU32 element_index = i % size_of_each_bucket;
		return (*bucket_list[bucket_index]).data[element_index];
	}
	inline const T &operator[](tfxU32 i) const {
		TFX_ASSERT(i < current_size);        //Index is out of bounds
		tfxU32 bucket_index = i / size_of_each_bucket;
		tfxU32 element_index = i % size_of_each_bucket;
		return (*bucket_list[bucket_index]).data[element_index];
	}
	inline T *begin() { return bucket_list.current_size ? (T *)bucket_list[0]->data.data : nullptr; }
	inline const T *begin() const { return bucket_list.current_size ? (T *)bucket_list[0]->data.data : nullptr; }
	inline T *end() { return bucket_list.current_size ? (T *)bucket_list[(current_size - 1) / size_of_each_bucket]->data.end() : nullptr; }
	inline const T *end() const { return bucket_list.current_size ? (T *)bucket_list[(current_size - 1) / size_of_each_bucket]->data.end() : nullptr; }
	inline T &front() { TFX_ASSERT(current_size > 0); return bucket_list[0]->data.front(); }
	inline const T &front() const { TFX_ASSERT(current_size > 0); return bucket_list[0]->data.front(); }
	inline T &back() { TFX_ASSERT(current_size > 0); 
		tfxU32 bucket = (current_size - 1) / size_of_each_bucket; 
		return bucket_list[bucket]->data.back(); }
	inline const T &back() const { TFX_ASSERT(current_size > 0); return bucket_list[(current_size - 1) / size_of_each_bucket]->data.back(); }
	inline tfxU32        active_buckets() { return current_size == 0 ? 0 : current_size / size_of_each_bucket + 1; }
	inline void         clear() {
		for (tfx_bucket_t<T> *bucket : bucket_list) {
			bucket->data.clear();
		}
		current_size = 0;
	}

	inline tfx_bucket_t<T> *add_bucket(tfxU32 size_of_each_bucket) {
		//current_bucket must be the last bucket in the chain
		tfx_bucket_t<T> *bucket = tfxCreateBucket<T>(size_of_each_bucket);
		bucket_list.push_back(bucket);
		return bucket;
	}

	inline T &push_back(const T &v) {
		if (current_size == capacity) {
			add_bucket(size_of_each_bucket);
			capacity += size_of_each_bucket;
		}
		tfxU32 current_bucket = current_size / size_of_each_bucket;
		bucket_list[current_bucket]->data.push_back(v);
		current_size++;
		return bucket_list[current_bucket]->data.back();
	}

	inline tfxU32 locked_push_back(const T &v) {
		while (tfx__compare_and_exchange(&locked, 1, 0) != 0);

		push_back(v);
		tfxU32 index = current_size - 1;

		tfx__store_release(&locked, 0);
		return index;
	}

	inline T *insert(tfxU32 insert_index, const T &v) {
		TFX_ASSERT(insert_index < current_size);
		tfxU32 insert_bucket = insert_index / size_of_each_bucket;
		tfxU32 element_index = insert_index % size_of_each_bucket;
		if (bucket_list[insert_bucket]->data.current_size < bucket_list[insert_bucket]->data.capacity) {
			//We're inserting in the last bucket
			return bucket_list[insert_bucket]->data.insert(&bucket_list[insert_bucket]->data[element_index], v);
		}
		T end_element = bucket_list[insert_bucket]->data.pop_back();
		T end_element2;
		bool end_pushed = false;
		bool end2_pushed = true;
		bucket_list[insert_bucket]->data.insert(&bucket_list[insert_bucket]->data[element_index], v);
		tfxU32 current_insert_bucket = insert_bucket;
		tfxU32 alternator = 0;
		while (current_insert_bucket++ < active_buckets() - 1) {
			if (bucket_list[current_insert_bucket]->data.full()) {
				if (alternator == 0) {
					end_element2 = bucket_list[current_insert_bucket]->data.pop_back();
					end2_pushed = false;
					bucket_list[current_insert_bucket]->data.push_front(end_element);
					end_pushed = true;
				} else {
					end_element = bucket_list[current_insert_bucket]->data.pop_back();
					end_pushed = false;
					bucket_list[current_insert_bucket]->data.push_front(end_element2);
					end2_pushed = true;
				}
				alternator = alternator ^ 1;
			} else {
				bucket_list[current_insert_bucket]->data.push_front(alternator == 0 ? end_element : end_element2);
				end_pushed = true;
				end2_pushed = true;
				break;
			}
		}
		if (!end_pushed || !end2_pushed) {
			push_back(!end_pushed ? end_element : end_element2);
		} else {
			current_size++;
		}
		return &bucket_list[insert_bucket]->data[element_index];
	}

	inline T *insert(T *position, const T &v) {
		tfxU32 index = 0;
		bool find_result = find(position, index);
		TFX_ASSERT(find_result);    //Could not find the object to insert at, make sure it exists
		return insert(index, v);
	}

	inline void erase(tfxU32 index) {
		TFX_ASSERT(index < current_size);
		tfxU32 bucket_index = index / size_of_each_bucket;
		tfxU32 element_index = index % size_of_each_bucket;
		bucket_list[bucket_index]->data.erase(&bucket_list[bucket_index]->data[element_index]);
		current_size--;
		if (bucket_index == bucket_list.current_size - 1) {
			//We're erasing in the last bucket
			return;
		}
		tfxU32 current_bucket_index = bucket_index;
		while (current_bucket_index < active_buckets() - 1) {
			T front = bucket_list[current_bucket_index + 1]->data.pop_front();
			bucket_list[current_bucket_index]->data.push_back(front);
			current_bucket_index++;
		}
		trim_buckets();
	}

	inline void erase(T *it) {
		tfxU32 index = 0;
		bool find_result = find(it, index);
		TFX_ASSERT(find_result);    //pointer not found in list
		erase(index);
	}

	inline bool find(T *it, tfxU32 &index) {
		for (tfxU32 i = 0; i != current_size; ++i) {
			if (it == &(*this)[i]) {
				index = i;
				return true;
			}
		}
		return false;
	}

	inline T *find(T *it) {
		for (tfxU32 i = 0; i != current_size; ++i) {
			if (*it == (*this)[i]) {
				return &(*this)[i];
			}
		}
		return nullptr;
	}

	inline void trim_buckets() {
		if (active_buckets() < bucket_list.current_size) {
			for (tfxU32 i = active_buckets(); i != bucket_list.current_size; ++i) {
				bucket_list[i]->data.free();
				tfxFREE(bucket_list[i]);
				capacity -= size_of_each_bucket;
			}
			bucket_list.current_size -= bucket_list.current_size - active_buckets();
			if (bucket_list.current_size) {
				bucket_list.back()->data.current_size = current_size == size_of_each_bucket ? current_size : (current_size % size_of_each_bucket);
			}
		} else {
			if (bucket_list.current_size) {
				bucket_list.back()->data.current_size = current_size == size_of_each_bucket ? current_size : (current_size % size_of_each_bucket);
			}
		}
	}

};

template <typename T>
inline void tfxInitBucketArray(tfx_bucket_array_t<T> *bucket_array, tfxU32 size_of_each_bucket) {
	bucket_array->current_size = bucket_array->locked = bucket_array->capacity = 0;
	bucket_array->size_of_each_bucket = size_of_each_bucket;
}


#define tfxBucketLoop(bucket, index) tfxU32 index = 0; index != bucket.current_size; ++index

struct tfx_line_t {
	const char *start;
	const char *end;
	int length;
};


#endif

#ifdef __cplusplus
//A char buffer you can use to load a file into and read from
//Has no deconstructor so make sure you call Free() when done
//This is meant for limited usage in timeline fx only and not recommended for use outside!
typedef struct tfx_stream_s {
	tfxU32 magic;
	tfxU64 size;
	tfxU64 capacity;
	tfxU64 position;
	char *data;

	inline tfx_stream_s() { size = position = capacity = 0; data = nullptr; }
	inline tfx_stream_s(tfxU64 qty) { size = position = capacity = 0; data = nullptr; Resize(qty); }

	inline bool Read(char *dst, tfxU64 count) {
		if (count + position <= size) {
			memcpy(dst, data + position, count);
			position += count;
			return true;
		}
		return false;
	}
	tfx_line_t ReadLine();
	inline bool Write(void *src, tfxU64 count) {
		if (count + position <= size) {
			memcpy(data + position, src, count);
			position += count;
			return true;
		}
		return false;
	}
	void AddLine(const char *format, ...);
	void Appendf(const char *format, ...);
	void Appendv(const char *format, va_list args);
	void SetText(const char *text);
	inline void Append(char c) { if (size) { size--; } data[size] = c; size++; NullTerminate(); }
	inline bool EoF() { return position >= Length(); }
	inline void Seek(tfxU64 offset) {
		if (offset < size)
			position = offset;
		else
			position = size;
	}
	inline void TrimToZero() {
		if (size < capacity) {
			bool result = tfx_SafeMemset(data, data + size, '\0', capacity - size);
			TFX_ASSERT(result);
		}
	}

	inline bool            Empty() { return size == 0; }
	inline tfxU64        Size() { return size; }
	inline const tfxU64    Size() const { return size; }
	//Tests the last byte rather than the one past it. AddLine counts its terminator in size, but a
	//stream read off disk is sized to exactly the file, so data[size] is outside the allocation and
	//whatever it happens to hold decides whether the caller sees the last character.
	inline tfxU64        Length() { if (!data || size == 0) { return 0; } return data[size - 1] == '\0' ? size - 1 : size; }
	inline const tfxU64    Length() const { if (!data || size == 0) { return 0; } return data[size - 1] == '\0' ? size - 1 : size; }

	inline void            Free() { if (data) { size = position = capacity = 0; tfxFREE(data); data = nullptr; } }
	inline void         Clear() { if (data) { size = 0; } }

	inline void         GrowSize(tfxU64 extra_size) {
		Resize(size + extra_size);
	}
	inline void         Reserve(tfxU64 new_capacity) {
		if (new_capacity <= capacity) {
			return;
		}
		char *new_data = (char *)tfxALLOCATE_ALIGNED((tfxU64)new_capacity * sizeof(char), 16);
		memset(new_data, 0, new_capacity);
		TFX_ASSERT(new_data);    //Unable to allocate memory. Todo: better handling
		if (data) {
			memcpy(new_data, data, (tfxU64)size * sizeof(char));
			tfxFREE(data);
		}
		data = new_data;
		capacity = new_capacity;
	}
	inline void         Resize(tfxU64 new_size) {
		if (new_size <= capacity) {
			size = new_size;
			return;
		}
		Reserve(new_size);
		size = new_size;
		position = 0;
	}
	inline void            NullTerminate() { *(data + size++) = '\0'; }

} tfx_stream_t;

tfxMAKE_HANDLE(tfx_stream)

tfxAPI_EDITOR inline tfx_stream tfx__create_stream() {
	tfx_stream_t blank_stream = { 0 };
	tfx_stream stream = tfxNEW(tfx_stream);
	*stream = blank_stream;
	stream->magic = tfxINIT_MAGIC(tfx_struct_type_stream);
	return stream;
}

tfxAPI_EDITOR inline void tfx__free_stream(tfx_stream stream) {
	stream->Free();
	tfxFREE(stream);
}

#else

#define tfx_str_(size)	\
typedef struct tfx_str##size##_s {	\
	char data[size];	\
	tfxU32 current_size;	\
}tfx_str##size##_t

tfx_str_(32);
tfx_str_(64);
tfx_str_(128);
tfx_str_(256);
tfx_str_(512);

typedef struct tfx_storage_map_s {
	tfx_hasher_t hasher;
	tfx_vector_t map;
	tfx_vector_t data;
} tfx_storage_map_t;

typedef struct tfx_buffer_s {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 struct_size;
	tfxU32 alignment;
	void *data;
} tfx_buffer_t;

typedef struct tfx_bucket_array_s {
	tfxU32 current_size;
	tfxU32 capacity;
	tfxU32 size_of_each_bucket;
	tfxLONG volatile locked;
	tfx_vector_t bucket_list;
} tfx_bucket_array_t;

typedef struct tfx_str_s tfx_str_t;
typedef struct tfx_storage_map_s tfx_storage_map_t;
typedef struct tfx_soa_data_s tfx_soa_data_t;
typedef struct tfx_soa_buffer_s tfx_soa_buffer_t;
typedef struct tfx_bucket_s tfx_bucket_t;
typedef struct tfx_line_s tfx_line_t;
typedef struct tfx_stream_s {
	tfxU32 magic;
	tfxU64 size;
	tfxU64 capacity;
	tfxU64 position;
	char *data;
} tfx_stream_t;

tfxMAKE_HANDLE(tfx_stream)

#endif	//__cplusplus


//-----------------------------------------------------------
//Section: Global_Variables
//-----------------------------------------------------------
// Platform-specific synchronization wrapper

#ifndef tfxMAX_QUEUES
#define tfxMAX_QUEUES 64
#endif

#ifndef tfxMAX_QUEUE_ENTRIES
#define tfxMAX_QUEUE_ENTRIES 128
#endif
static_assert((tfxMAX_QUEUE_ENTRIES & (tfxMAX_QUEUE_ENTRIES - 1)) == 0, "tfxMAX_QUEUE_ENTRIES must be a power of two, because the queue's read and write counts wrap at 2^32");

typedef struct tfx_work_queue_s tfx_work_queue_t;

// Callback function type
typedef void (*tfx_work_queue_callback)(struct tfx_work_queue_s *queue, void *data);

typedef struct tfx_work_queue_entry_s {
	tfx_work_queue_callback call_back;
	void *data;
} tfx_work_queue_entry_t;

typedef struct tfx_work_queue_s {
	volatile tfx_uint entry_completion_goal;
	volatile tfx_uint entry_completion_count;
	volatile tfx_thread_access next_read_entry;		//Counts entries claimed and never wraps to the slot, so a claim can't succeed on a slot the producer has reused
	volatile tfx_thread_access next_write_entry;	//Counts entries published, the slot is the count % tfxMAX_QUEUE_ENTRIES
	volatile tfx_uint completing_thread_count;	//Debug only
	tfx_work_queue_entry_t entries[tfxMAX_QUEUE_ENTRIES];
} tfx_work_queue_t;

typedef struct tfx_queue_processor_s {
	tfx_sync_t sync;
	tfx_uint count;
	volatile tfx_thread_access end_all_threads;
	tfx_work_queue_t *queues[tfxMAX_QUEUES];
} tfx_queue_processor_t;

typedef struct tfx_data_types_dictionary_s {
	int initialised;
#ifdef __cplusplus
	tfx_storage_map_t<tfx_data_type> names_and_types;
#else
	tfx_storage_map_t names_and_types;
#endif
} tfx_data_types_dictionary_t;

//A slot keeps its library and local layer while that library is loaded, because a ribbon bakes its slot in at spawn
typedef struct tfx_global_ramp_layer_s {
	tfx_library library;				//NULL while the slot is free
	tfxU32 local_layer;
	tfxU32 library_layer_version;		//The library's color_ramp_layer_versions entry when the slot was last synced
	tfxU32 version;						//tfx_GetGlobalColorRampLayerVersion
} tfx_global_ramp_layer_t;

//Global variables
typedef struct tfx_storage_s {
	tfx_thread_access volatile pool_growth_access;
	tfxU32 memory_pool_count;
	size_t default_memory_pool_size;
	bool memory_pool_tip_shown;
	size_t memory_pool_sizes[tfxMAX_MEMORY_POOLS];
	tfx_pool *memory_pools[tfxMAX_MEMORY_POOLS];
	tfx_data_types_dictionary_t data_types;
	tfx_queue_processor_t thread_queues;
	tfx_hasher_t hasher;
#ifdef __cplusplus
	tfx_storage_map_t<tfx_stage> stages;
	tfx_storage_map_t<tfx_library> libraries;
	tfx_storage_map_t<tfx_animation_manager> animation_managers;
	tfx_storage_map_t<tfxU32> graph_indexes;
	tfx_storage_map_t<tfxU32> tips_shown;				//Path hashes of effects whose once per process tips have been shown
#else
	tfx_storage_map_t stages;
	tfx_storage_map_t libraries;
	tfx_storage_map_t animation_managers;
	tfx_storage_map_t graph_indexes;
	tfx_storage_map_t tips_shown;
#endif
	tfx_sync_t tips_mutex;
	tfx_buffer_t gpu_graph_data;
#ifdef __cplusplus
	tfx_vector_t<tfxU32> free_graph_lookup_blocks;		//Offsets of blocks released by freed template emitters, emptied by every rebuild
#else
	tfx_vector_t free_graph_lookup_blocks;
#endif
	tfxU32 gpu_graph_lookups_version;					//tfx_GetGPUGraphLookupsVersion
	//Filled by tfx_UpdateGlobalGPUData from every placed library, in tfxStore->libraries order
#ifdef __cplusplus
	tfx_vector_t<tfx_gpu_particle_properties_t> global_particle_properties;
	tfx_vector_t<tfx_global_ramp_layer_t> global_ramp_layers;
	tfx_vector_t<tfxU32> free_global_ramp_layers;
#else
	tfx_vector_t global_particle_properties;
	tfx_vector_t global_ramp_layers;
	tfx_vector_t free_global_ramp_layers;
#endif
	tfx_gpu_shapes global_gpu_shapes;
	tfxU32 global_particle_properties_version;
	tfxU32 global_color_ramps_version;
	tfxU32 global_gpu_shapes_version;
	bool global_layout_changed;							//A library was created or freed since the last sync
	bool global_layout_complete;						//Every library was placed by the last sync
	float gpu_sizing_update_rate;						//tfx_SetGPUSizingUpdateRate
	tfx_ribbon_buffer_requirements ribbon_buffer_requirements;
#ifdef _WIN32
	void *threads[tfxMAX_THREADS];
#else
	pthread_t threads[tfxMAX_THREADS];
#endif
	tfxU32 thread_count;
} tfx_storage_t;

struct tfx_vec3_t;

typedef struct tfx_context_s {
	tfx_storage_t store;
	tfx_allocator *memory_allocator;
	tfx_allocation_callbacks_t allocation_callbacks;
	int number_of_threads_in_addition_to_main;
	bool suspended;
	tfxU32 stage_index_counter;
	tfxU32 library_path_cache_counter;
	tfxU32 volatile tracy_worker_count;
	tfx_vector_t<tfx_vec3_t> icosphere_points[6];
} tfx_context_t;

extern tfx_context tfxCurrentContext;

#define tfxStore (&tfxCurrentContext->store)
#define tfxMemoryAllocator (tfxCurrentContext->memory_allocator)
#define tfxNumberOfThreadsInAdditionToMain (tfxCurrentContext->number_of_threads_in_addition_to_main)
#define tfxIcospherePoints (tfxCurrentContext->icosphere_points)

//-----------------------------------------------------------
//Section: Multithreading_Work_Queues
//-----------------------------------------------------------

//Tried to keep this as simple as possible, was originally based on Casey Muratory's Hand Made Hero threading which used the Windows API for
//threading but for the sake of supporting other platforms I changed it to use std::thread which was actually a lot more simple to do then 
//I expected. I just had to swap the semaphores for condition_variable and that was pretty much it other then obviously using std::thread as well.
//There is a single thread pool created to serve multiple queues. Currently each effect manager that you create will have it's own queue and then
//each emitter that the effect manager uses will be given it's own thread.

// Platform-specific atomic operations
tfxINTERNAL inline tfxU32 tfx__atomic_increment(volatile tfxU32 *value) {
#ifdef _WIN32
	return _InterlockedIncrement((long *)value);
#else
	return __sync_fetch_and_add(value, 1) + 1;
#endif
}

tfxINTERNAL inline int tfx__atomic_compare_exchange(volatile int *dest, int exchange, int comparand) {
#ifdef _WIN32
	return _InterlockedCompareExchange((long *)dest, exchange, comparand) == comparand;
#else
	return __sync_bool_compare_and_swap(dest, comparand, exchange);
#endif
}


// Initialize queue processor
tfxINTERNAL inline void tfx__initialise_thread_queues(tfx_queue_processor_t *queues) {
	queues->count = 0;
	memset(queues->queues, 0, tfxMAX_QUEUES * sizeof(void *));
	tfx__sync_init(&queues->sync);
	queues->end_all_threads = 0;
}

tfxINTERNAL inline void tfx__cleanup_thread_queues(tfx_queue_processor_t *queues) {
	tfx__sync_cleanup(&queues->sync);
}

tfxINTERNAL inline void tfx__push_queue_work(tfx_queue_processor_t *thread_processor, tfx_work_queue_t *queue) {
	tfx__sync_lock(&thread_processor->sync);

	while (thread_processor->count >= tfxMAX_QUEUES) {
		tfx__sync_wait_empty(&thread_processor->sync);
	}

	thread_processor->queues[thread_processor->count++] = queue;
	tfx__sync_signal_full(&thread_processor->sync);

	tfx__sync_unlock(&thread_processor->sync);
}

//Call before freeing a queue: entries its producer ran itself leave their pointers on the list for a worker to pop later
tfxINTERNAL inline void tfx__remove_queue_work(tfx_queue_processor_t *thread_processor, tfx_work_queue_t *queue) {
	tfx__sync_lock(&thread_processor->sync);

	tfx_uint kept_count = 0;
	for (tfx_uint slot = 0; slot != thread_processor->count; ++slot) {
		if (thread_processor->queues[slot] != queue) {
			thread_processor->queues[kept_count++] = thread_processor->queues[slot];
		}
	}
	if (kept_count != thread_processor->count) {
		thread_processor->count = kept_count;
		tfx__sync_broadcast_empty(&thread_processor->sync);
	}

	tfx__sync_unlock(&thread_processor->sync);
}

//-----------------------------------------------------------
//Denormal (subnormal) handling for particle work.
//Flushing denormals is an optimisation controlling how SSE/AVX handles subnormals to avoid extra cpu cycles
//-----------------------------------------------------------
#define tfxDENORMAL_FLUSH_BITS 0x8040

tfxINTERNAL inline tfxU32 tfx__begin_flush_denormals() {
#if defined(tfxX86) && !defined(__wasm__)
	tfxU32 previous_control_state = _mm_getcsr();
	if ((previous_control_state & tfxDENORMAL_FLUSH_BITS) != tfxDENORMAL_FLUSH_BITS) {
		_mm_setcsr(previous_control_state | tfxDENORMAL_FLUSH_BITS);
	}
	return previous_control_state;
#else
	//AArch64 has an equivalent FPCR.FZ bit, but its implementations handle subnormals in hardware
	//without the x86 penalty, so there is nothing here to buy. WASM has no MXCSR register.
	return 0;
#endif
}

tfxINTERNAL inline void tfx__end_flush_denormals(tfxU32 previous_control_state) {
#if defined(tfxX86) && !defined(__wasm__)
	if ((previous_control_state & tfxDENORMAL_FLUSH_BITS) != tfxDENORMAL_FLUSH_BITS) {
		_mm_setcsr(previous_control_state);
	}
#else
	(void)previous_control_state;
#endif
}

//Field by field, because a claimant that then loses the claim may be copying the slot while the producer writes it again
tfxINTERNAL inline tfx_work_queue_entry_t tfx__load_work_queue_entry(tfx_work_queue_entry_t *slot) {
	tfx_work_queue_entry_t entry;
	entry.call_back = tfx__load_relaxed(&slot->call_back);
	entry.data = tfx__load_relaxed(&slot->data);
	return entry;
}

//Pops a queue and claims its next entry under the list lock, so a queue tfx__remove_queue_work took off the list is never read. Returns NULL when nothing was claimed
tfxINTERNAL inline tfx_work_queue_t *tfx__claim_queue_work(tfx_queue_processor_t *thread_processor, tfx_work_queue_entry_t *out_entry) {
	tfx__sync_lock(&thread_processor->sync);

	while (thread_processor->count == 0 && !tfx__load_acquire(&thread_processor->end_all_threads)) {
		tfx__sync_wait_full(&thread_processor->sync);
	}

	tfx_work_queue_t *claimed_queue = NULL;
	if (thread_processor->count > 0) {
		tfx_work_queue_t *queue = thread_processor->queues[--thread_processor->count];
		tfx__sync_signal_empty(&thread_processor->sync);
		tfx_thread_access read_entry = tfx__load_acquire(&queue->next_read_entry);
		if (read_entry != tfx__load_acquire(&queue->next_write_entry)) {
			//Copied before the claim, because once the read count moves on the producer may write this slot again
			*out_entry = tfx__load_work_queue_entry(&queue->entries[read_entry % tfxMAX_QUEUE_ENTRIES]);
			if (tfx__compare_and_exchange(&queue->next_read_entry, read_entry + 1, read_entry) == read_entry) {
				claimed_queue = queue;
			}
		}
	}

	tfx__sync_unlock(&thread_processor->sync);
	return claimed_queue;
}

tfxINTERNAL inline bool tfx__do_next_work_queue(tfx_queue_processor_t *queue_processor) {
	tfx_work_queue_entry_t entry;
	tfx_work_queue_t *queue = tfx__claim_queue_work(queue_processor, &entry);
	if (queue) {
		entry.call_back(queue, entry.data);
		tfx__atomic_increment(&queue->entry_completion_count);
	}
	return tfx__load_acquire(&queue_processor->end_all_threads) != 0;
}

tfxINTERNAL inline void tfx__do_next_work_queue_entry(tfx_work_queue_t *queue) {
	tfx_thread_access read_entry = tfx__load_acquire(&queue->next_read_entry);
	if (read_entry != tfx__load_acquire(&queue->next_write_entry)) {
		//Copied before the claim, because once the read count moves on the producer may write this slot again
		tfx_work_queue_entry_t entry = tfx__load_work_queue_entry(&queue->entries[read_entry % tfxMAX_QUEUE_ENTRIES]);
		if (tfx__compare_and_exchange(&queue->next_read_entry, read_entry + 1, read_entry) == read_entry) {
			tfxU32 previous_control_state = tfx__begin_flush_denormals();
			entry.call_back(queue, entry.data);
			tfx__end_flush_denormals(previous_control_state);
			tfx__atomic_increment(&queue->entry_completion_count);
		}
	}
}

tfxINTERNAL inline void tfx__add_work_queue_entry(tfx_work_queue_t *queue, void *data, tfx_work_queue_callback call_back) {
	if (!tfxStore->thread_count) {
		tfxU32 previous_control_state = tfx__begin_flush_denormals();
		call_back(queue, data);
		tfx__end_flush_denormals(previous_control_state);
		return;
	}

	tfx_thread_access write_entry = queue->next_write_entry;
	while (write_entry - tfx__load_acquire(&queue->next_read_entry) == tfxMAX_QUEUE_ENTRIES) {        //Not enough room in work queue
		//We can do this because we're single producer
		tfx__do_next_work_queue_entry(queue);
	}
	tfx_work_queue_entry_t *slot = &queue->entries[write_entry % tfxMAX_QUEUE_ENTRIES];
	tfx__store_relaxed(&slot->data, data);
	tfx__store_relaxed(&slot->call_back, call_back);
	tfx__atomic_increment(&queue->entry_completion_goal);

	tfx__writebarrier;

	tfx__push_queue_work(&tfxStore->thread_queues, queue);
	tfx__store_release(&queue->next_write_entry, write_entry + 1);

}

tfxINTERNAL inline void tfx__complete_all_work(tfx_work_queue_t *queue) {
#ifndef NDEBUG
	//A second completer's reset below would release the producer while its work is still running
	tfx_uint completing_threads = tfx__atomic_increment(&queue->completing_thread_count);
	TFX_ASSERT(completing_threads == 1 && "Only the thread that adds work to a queue may complete it");
#endif
	//Acquire, so the work the entries did is visible once the count is reached
	while (queue->entry_completion_goal != tfx__load_acquire(&queue->entry_completion_count)) {
		tfx__do_next_work_queue_entry(queue);
	}
	queue->entry_completion_count = 0;
	queue->entry_completion_goal = 0;
#ifndef NDEBUG
	tfx_AtomicAdd32(&queue->completing_thread_count, 0u - 1u);
#endif
}

#ifdef _WIN32
unsigned TFX_THREAD_CALL tfx__thread_worker(void *arg);
#else
void *tfx__thread_worker(void *arg);
#endif

// Thread creation helper function
tfxINTERNAL inline int tfx__create_worker_thread(tfx_storage_t * storage, int thread_index) {
#ifdef _WIN32
	storage->threads[thread_index] = (void *)_beginthreadex(
		NULL,
		0,
		tfx__thread_worker,
		&storage->thread_queues,
		0,
		NULL
	);
	return storage->threads[thread_index] != NULL;
#else
	return pthread_create(
		&storage->threads[thread_index],
		NULL,
		tfx__thread_worker,
		&storage->thread_queues
	) == 0;
#endif
}

// Thread cleanup helper function. Implemented in timelinefx.cpp: the Win32 path
// uses WaitForSingleObject/CloseHandle which need <Windows.h>.
void tfx__cleanup_thread(tfx_storage_t *storage, int thread_index);

// Create a single thread that runs a function once (not a pool worker).
// Use tfx__join_thread to wait for it to complete and clean up the handle.
tfxINTERNAL inline int tfx__create_thread(
#ifdef _WIN32
	void **thread_handle,
	unsigned (TFX_THREAD_CALL *proc)(void *),
#else
	pthread_t *thread_handle,
	void *(*proc)(void *),
#endif
	void *data)
{
#ifdef _WIN32
	*thread_handle = (void *)_beginthreadex(NULL, 0, proc, data, 0, NULL);
	return *thread_handle != NULL;
#else
	return pthread_create(thread_handle, NULL, proc, data) == 0;
#endif
}

// Wait for a thread created with tfx__create_thread to finish and clean up the
// handle. Implemented in timelinefx.cpp (Win32 path needs <Windows.h>).
#ifdef _WIN32
void tfx__join_thread(void **thread_handle);
#else
void tfx__join_thread(pthread_t *thread_handle);
#endif

// Implemented in timelinefx.cpp â€” the Win32 path uses GetSystemInfo (needs
// <Windows.h>).
tfxAPI unsigned int tfx_HardwareConcurrency(void);

// Safe version that always returns at least 1
tfxAPI unsigned int tfx_HardwareConcurrencySafe(void);

//-----------------------------------------------------------
//Section: Vector_Math
//-----------------------------------------------------------

#ifdef __cplusplus
//Just the very basic vector types that we need
struct tfx_vec2_t {
	float x, y;

	tfx_vec2_t() { x = y = 0.f; }
	tfx_vec2_t(float _x, float _y) : x(_x), y(_y) {}

	inline void operator=(float v) { x = v; y = v; }

	inline tfx_vec2_t operator+(tfx_vec2_t v) { return tfx_vec2_t(x + v.x, y + v.y); }
	inline void operator+=(tfx_vec2_t v) { x += v.x; y += v.y; }
	inline tfx_vec2_t operator-(tfx_vec2_t v) { return tfx_vec2_t(x - v.x, y - v.y); }
	inline tfx_vec2_t operator-() { return tfx_vec2_t(-x, -y); }
	inline void operator-=(tfx_vec2_t v) { x -= v.x; y -= v.y; }
	inline tfx_vec2_t operator*(tfx_vec2_t v) { return tfx_vec2_t(x * v.x, y * v.y); }
	inline void operator*=(tfx_vec2_t v) { x *= v.x; y *= v.y; }
	inline tfx_vec2_t operator/(tfx_vec2_t v) { return tfx_vec2_t(x / v.x, y / v.y); }
	inline void operator/=(tfx_vec2_t v) { x /= v.x; y /= v.y; }
	inline tfx_vec2_t operator+(float v) { return tfx_vec2_t(x + v, y + v); }
	inline tfx_vec2_t operator-(float v) { return tfx_vec2_t(x - v, y - v); }
	inline tfx_vec2_t operator*(float v) { return tfx_vec2_t(x * v, y * v); }
	inline void operator*=(float v) { x *= v; y *= v; }
	inline bool operator>(tfx_vec2_t &v) { return x + y > v.x + v.y; }
	inline tfx_vec2_t operator/(float v) { return tfx_vec2_t(x / v, y / v); }

	inline tfx_vec2_t operator+(float v) const { return tfx_vec2_t(x + v, y + v); }
	inline tfx_vec2_t operator-(float v) const { return tfx_vec2_t(x - v, y - v); }
	inline tfx_vec2_t operator*(float v) const { return tfx_vec2_t(x * v, y * v); }
	inline tfx_vec2_t operator/(float v) const { return tfx_vec2_t(x / v, y / v); }

	inline tfx_vec2_t operator+(const tfx_vec2_t &v) const { return tfx_vec2_t(x + v.x, y + v.y); }
	inline tfx_vec2_t operator-(const tfx_vec2_t &v) const { return tfx_vec2_t(x - v.x, y - v.y); }
	inline tfx_vec2_t operator*(const tfx_vec2_t &v) const { return tfx_vec2_t(x * v.x, y * v.y); }
	inline tfx_vec2_t operator/(const tfx_vec2_t &v) const { return tfx_vec2_t(x / v.x, y / v.y); }

	inline bool IsNill() { return !x && !y; }
};
inline tfx_vec2_t operator*(float ls, tfx_vec2_t rs) { return tfx_vec2_t(rs.x * ls, rs.y * ls); }

struct tfx_vec3_t {
	union {
		struct { float x, y, z; };
		struct { float pitch, yaw, roll; };
	};

	tfx_vec3_t() { x = y = z = 0.f; }
	tfx_vec3_t(float v) : x(v), y(v), z(v) {}
	tfx_vec3_t(float _x, float _y, float _z) : x(_x), y(_y), z(_z) {}
	inline void operator=(const tfx_vec2_t &v) { x = v.x; y = v.y; }

	inline tfx_vec2_t xy() const { return tfx_vec2_t(x, y); }

	inline bool operator==(const tfx_vec3_t &v) const { return x == v.x && y == v.y && z == v.z; }
	inline bool operator!=(const tfx_vec3_t &v) const { return x != v.x || y != v.y || z != v.z; }

	inline tfx_vec3_t operator+(const tfx_vec3_t &v) const { return tfx_vec3_t(x + v.x, y + v.y, z + v.z); }
	inline tfx_vec3_t operator-(const tfx_vec3_t &v) const { return tfx_vec3_t(x - v.x, y - v.y, z - v.z); }
	inline tfx_vec3_t operator*(const tfx_vec3_t &v) const { return tfx_vec3_t(x * v.x, y * v.y, z * v.z); }
	inline tfx_vec3_t operator/(const tfx_vec3_t &v) const { return tfx_vec3_t(x / v.x, y / v.y, z / v.z); }

	inline tfx_vec3_t operator-() const { return tfx_vec3_t(-x, -y, -z); }

	inline void operator-=(const tfx_vec3_t &v) { x -= v.x; y -= v.y; z -= v.z; }
	inline void operator+=(const tfx_vec3_t &v) { x += v.x; y += v.y; z += v.z; }
	inline void operator*=(const tfx_vec3_t &v) { x *= v.x; y *= v.y; z *= v.z; }
	inline void operator/=(const tfx_vec3_t &v) { x /= v.x; y /= v.y; z /= v.z; }

	inline void operator-=(const tfx_vec2_t &v) { x -= v.x; y -= v.y; }
	inline void operator+=(const tfx_vec2_t &v) { x += v.x; y += v.y; }
	inline void operator*=(const tfx_vec2_t &v) { x *= v.x; y *= v.y; }
	inline void operator/=(const tfx_vec2_t &v) { x /= v.x; y /= v.y; }

	inline tfx_vec3_t operator+(float v) const { return tfx_vec3_t(x + v, y + v, z + v); }
	inline tfx_vec3_t operator-(float v) const { return tfx_vec3_t(x - v, y - v, z - v); }
	inline tfx_vec3_t operator*(float v) const { return tfx_vec3_t(x * v, y * v, z * v); }
	inline tfx_vec3_t operator/(float v) const { return tfx_vec3_t(x / v, y / v, z / v); }

	inline void operator*=(float v) { x *= v; y *= v; z *= v; }
	inline void operator/=(float v) { x /= v; y /= v; z /= v; }
	inline void operator+=(float v) { x += v; y += v; z += v; }
	inline void operator-=(float v) { x -= v; y -= v; z -= v; }

	inline bool IsNill() { return !x && !y && !z; }
};

struct tfx_vec4_t {
	union {
		struct { float x, y, z, w; };
		struct { float c0, c1, c2, c3; };
	};

	tfx_vec4_t() { x = y = z = w = 0.f; }
	tfx_vec4_t(float _x, float _y, float _z, float _w) : x(_x), y(_y), z(_z), w(_w) {}
	tfx_vec4_t(tfx_vec2_t vec1, tfx_vec2_t vec2) : x(vec1.x), y(vec1.y), z(vec2.x), w(vec2.y) {}
	tfx_vec4_t(tfx_vec3_t vec) : x(vec.x), y(vec.y), z(vec.z), w(0.f) {}
	tfx_vec4_t(tfx_vec3_t vec, float _w) : x(vec.x), y(vec.y), z(vec.z), w(_w) {}

	inline tfx_vec2_t xy() { return tfx_vec2_t(x, y); }
	inline tfx_vec2_t zw() { return tfx_vec2_t(z, w); }
	inline tfx_vec3_t xyz() { return tfx_vec3_t(x, y, z); }

	inline tfx_vec2_t xy() const { return tfx_vec2_t(x, y); }
	inline tfx_vec2_t zw() const { return tfx_vec2_t(z, w); }
	inline tfx_vec3_t xyz() const { return tfx_vec3_t(x, y, z); }

	inline void operator=(const tfx_vec2_t &v) { x = v.x; y = v.y; }
	inline void operator=(const tfx_vec3_t &v) { x = v.x; y = v.y; z = v.z; }

	inline tfx_vec4_t operator+(const tfx_vec4_t &v) { return tfx_vec4_t(x + v.x, y + v.y, z + v.z, w + v.w); }
	inline tfx_vec4_t operator-(const tfx_vec4_t &v) { return tfx_vec4_t(x - v.x, y - v.y, z - v.z, w - v.w); }
	inline tfx_vec4_t operator-() { return tfx_vec4_t(-x, -y, -z, -w); }
	inline tfx_vec4_t operator*(const tfx_vec4_t &v) { return tfx_vec4_t(x * v.x, y * v.y, z * v.z, w * v.w); }
	inline tfx_vec4_t operator/(const tfx_vec4_t &v) { return tfx_vec4_t(x / v.x, y / v.y, z / v.z, w / v.w); }

	inline void operator-=(const tfx_vec4_t &v) { x -= v.x; y -= v.y; z -= v.z; w -= v.w; }
	inline void operator+=(const tfx_vec4_t &v) { x += v.x; y += v.y; z += v.z; w += v.w; }
	inline void operator*=(const tfx_vec4_t &v) { x *= v.x; y *= v.y; z *= v.z; w *= v.w; }
	inline void operator/=(const tfx_vec4_t &v) { x /= v.x; y /= v.y; z /= v.z; w /= v.w; }

	inline void operator-=(const tfx_vec3_t &v) { x -= v.x; y -= v.y; z -= v.z; }
	inline void operator+=(const tfx_vec3_t &v) { x += v.x; y += v.y; z += v.z; }
	inline void operator*=(const tfx_vec3_t &v) { x *= v.x; y *= v.y; z *= v.z; }
	inline void operator/=(const tfx_vec3_t &v) { x /= v.x; y /= v.y; z /= v.z; }

	inline void operator-=(const tfx_vec2_t &v) { x -= v.x; y -= v.y; }
	inline void operator+=(const tfx_vec2_t &v) { x += v.x; y += v.y; }
	inline void operator*=(const tfx_vec2_t &v) { x *= v.x; y *= v.y; }
	inline void operator/=(const tfx_vec2_t &v) { x /= v.x; y /= v.y; }

	inline tfx_vec4_t operator+(float v) const { return tfx_vec4_t(x + v, y + v, z + v, w + v); }
	inline tfx_vec4_t operator-(float v) const { return tfx_vec4_t(x - v, y - v, z - v, w - v); }
	inline tfx_vec4_t operator*(float v) const { return tfx_vec4_t(x * v, y * v, z * v, w * v); }
	inline tfx_vec4_t operator/(float v) const { return tfx_vec4_t(x / v, y / v, z / v, w / v); }

	inline void operator*=(float v) { x *= v; y *= v; z *= v; w *= v; }
	inline void operator/=(float v) { x /= v; y /= v; z /= v; w /= v; }
	inline void operator+=(float v) { x += v; y += v; z += v; w += v; }
	inline void operator-=(float v) { x -= v; y -= v; z -= v; w -= v; }
};

struct tfx_quaternion_t {
	float w, x, y, z;

	tfx_quaternion_t() : w(0.f), x(0.f), y(0.f), z(0.f) {}
	tfx_quaternion_t(float w, float x, float y, float z) : w(w), x(x), y(y), z(z) {}

	tfx_vec3_t xyz() { return tfx_vec3_t(x, y, z); }
	tfx_vec4_t vec4() { return tfx_vec4_t(x, y, z, w); }
	tfx_quaternion_t operator*(const tfx_quaternion_t &q) const {
		return tfx_quaternion_t(
			w * q.w - x * q.x - y * q.y - z * q.z,
			w * q.x + x * q.w + y * q.z - z * q.y,
			w * q.y - x * q.z + y * q.w + z * q.x,
			w * q.z + x * q.y - y * q.x + z * q.w
		);
	}

};

#else

typedef struct tfx_vec2_s {
	float x, y;
} tfx_vec2_t;

typedef struct tfx_vec3_s {
	union {
		struct { float x, y, z; };
		struct { float pitch, yaw, roll; };
	};
} tfx_vec3_t;

typedef struct tfx_vec4_s {
	union {
		struct { float x, y, z, w; };
		struct { float c0, c1, c2, c3; };
	};
} tfx_vec4_t;

typedef struct tfx_quaternion_s {
	float w, x, y, z;
} tfx_quaternion_t;

#endif

tfxINTERNAL tfx_quaternion_t tfx__normalize_quaternion(tfx_quaternion_t * q);
tfxINTERNAL tfx_quaternion_t tfx__quaternion_from_axis_angle(float x, float y, float z, float angle);

const float tfxONE_DIV_255 = 1 / 255.f;

typedef struct tfx_rgba8_s {
	union {
		struct {
			tfxU32 r : 8;
			tfxU32 g : 8;
			tfxU32 b : 8;
			tfxU32 a : 8;
		};
		struct { tfxU32 color; };
	};
} tfx_rgba8_t;


typedef struct tfx_rgb_s {
	float r, g, b;
} tfx_rgb_t;

typedef struct tfx_hsv_s {
	float h, s, v;
} tfx_hsv_t;

const tfxWideArray one_div_511_wide = tfxWideSetConst(1 / 511.f);
const tfxWideArray one_div_32767_wide = tfxWideSetConst(1 / 32767.f);

#define tfxPACKED_Y_NORMAL_3D 0x1FFFF9FF
#define tfxPACKED_W_QUATERNION 0x7FFF000000000000ULL
typedef struct tfx_rgba_s {
	float r, g, b, a;
} tfx_rgba_t;

typedef struct tfx_mat4_s {
	tfx_vec4_t v[4];
} tfx_mat4_t TFX_ALIGN_AFFIX(16);


struct tfx_mat3_t {
	tfx_vec3_t v[3];
};

//-----------------------------------------------------------
//Section: Profiling
//-----------------------------------------------------------


//Profiling is delegated entirely to Tracy. The library used to carry its own sampling
//profiler here (a global array of per-function snapshot rings, indexed by __COUNTER__,
//accumulated with atomics). It was a bit lackluster so I just decided to use tracy instead
//
//tfxPROFILE is scope based: it times from the point of declaration to the end of the
//enclosing scope. tfxPROFILE_NAMED gives the zone an explicit name instead of taking the
//enclosing function's.
//
//tfxPROFILE_VALUE and tfxPROFILE_TEXT attach the amount of work a zone did to the zone, which is
//what makes a zone time divisible into a per unit cost. Both need a tfxPROFILE in the same scope.
//They are not interchangeable in the profiler: the value shows in the zone info panel, but only the
//text reaches the Find Zone "Filter user text" box and its group by, which is where a histogram gets
//narrowed to one batch size.
//
//Tracy's zone macros are C++ only. The C path of this header (and any C translation unit
//that includes it) compiles the markers away, which is fine because every tfxPROFILE site
//lives in timelinefx.cpp.
#if defined(tfxTRACY) && defined(__cplusplus)

#include <tracy/Tracy.hpp>

#if defined(tfxTRACY_TRANSIENT) && defined(TRACY_ENABLE)
#define tfxPROFILE SuppressVarShadowWarning(ZoneTransient(___tracy_scoped_zone, true))
#define tfxPROFILE_NAMED(name) SuppressVarShadowWarning(ZoneTransientN(___tracy_scoped_zone, name, true))
#else
#define tfxPROFILE ZoneScoped
#define tfxPROFILE_NAMED(name) ZoneScopedN(name)
#endif
#define tfxPROFILE_VALUE(value) ZoneValue(value)
#define tfxPROFILE_TEXT(format, ...) ZoneTextF(format, ##__VA_ARGS__)

#else

#define tfxPROFILE ((void)0)
#define tfxPROFILE_NAMED(name) ((void)0)
#define tfxPROFILE_VALUE(value) ((void)0)
#define tfxPROFILE_TEXT(format, ...) ((void)0)

#endif

//Time spent in each phase of tfx__update_stage_tick, for the tfx_bench_phases target only. Without tfxBENCH_PHASES the macros are nothing.
//BEGIN and END for a phase go in the same scope
#ifdef tfxBENCH_PHASES
typedef enum tfx_bench_phase {
	tfx_bench_phase_warmup,
	tfx_bench_phase_spawn,
	tfx_bench_phase_ribbons,
	tfx_bench_phase_control,
	tfx_bench_phase_age,
	tfx_bench_phase_sort_write,
	tfx_bench_phase_count
} tfx_bench_phase;
extern tfxU64 tfx_bench_phase_totals[tfx_bench_phase_count];	//Nanoseconds, written only by the stage's update thread
tfxU64 tfx__bench_phase_nanoseconds(void);
#define tfxBENCH_PHASE_BEGIN(phase) const tfxU64 tfx_bench_phase_start_##phase = tfx__bench_phase_nanoseconds()
#define tfxBENCH_PHASE_END(phase) tfx_bench_phase_totals[tfx_bench_phase_##phase] += tfx__bench_phase_nanoseconds() - tfx_bench_phase_start_##phase
#else
#define tfxBENCH_PHASE_BEGIN(phase) ((void)0)
#define tfxBENCH_PHASE_END(phase) ((void)0)
#endif

//-----------------------------------------------------------
//Section: File_IO
//-----------------------------------------------------------

const tfxU32 tfxMAGIC_NUMBER = 559433300;                //'!XFT'
const tfxU32 tfxMAGIC_NUMBER_INVENTORY = 559304265;      //'!VNI'
//The clip window can zoom in at most this far before the stored path samples start to be magnified
#define tfxRIBBON_MAX_SAMPLES_PER_SEGMENT 8

const tfxU32 tfxFILE_VERSION = 12;//Any version before 3 was when 2d effects were still a thing. 4 replaced ribbon clip_start/clip_end with clip_offset/clip_size. 5 added the effect bookmarks block. 6 records a tfx_image_format in the shape row field that used to be import_filter. 7 added the spawn maps block for the Bitmap emission type. 8 added the layers block and the emitters' alpha_threshold. 9 added each layer's max_particles, writes every layer up to the count including Default, Depth and gaps, and stores baked sprite data per layer offsets sparsely. 10 added the hue graphs, growing each baked ribbon emitter's graph rows from 23 to 25. 11 added the effect LoD distances and the emitters' LoD amount graphs. 12 writes block tags such as [effect] in place of the context numbers, and bools as 0 or 1.

#define tfxLIBRARY_DATA_FILE "effects.txt"
//The first line of effects.txt, and what tells a library folder from any other directory
#define tfxLIBRARY_VERSION_KEY "library_version="
#define tfxFILE_VERSION_KEY "file_version="
#define tfxLIBRARY_VERSION_KEY_LENGTH (sizeof(tfxLIBRARY_VERSION_KEY) - 1)
#define tfxFILE_VERSION_KEY_LENGTH (sizeof(tfxFILE_VERSION_KEY) - 1)
#define tfxFOLDER_SHAPES_DIRECTORY "shapes"

typedef struct tfx_package_entry_info_t {
	tfx_str512_t file_name;                     //The name of the file stored in the package
	tfxU64 offset_from_start_of_file;           //Offset from the start of the file to where the file is located
	tfxU64 file_size;                           //The size of the file
	tfx_stream_t data;                          //The file data
} tfx_package_entry_info_t;

#ifdef __cplusplus

typedef struct tfx_package_inventory_t {
	tfxU32 magic_number;                        //Magic number to confirm format of the Inventory
	tfxU32 entry_count;                         //Number of files in the inventory
	tfx_storage_map_t<tfx_package_entry_info_t> entries;        //The inventory list

	tfx_package_inventory_t() :
		magic_number(0),
		entry_count(0)
	{}
} tfx_package_inventory_t;

#else
typedef struct tfx_package_inventory_t {
	tfxU32 magic_number;                        //Magic number to confirm format of the Inventory
	tfxU32 entry_count;                         //Number of files in the inventory
	tfx_storage_map_t entries;                  //The inventory list
} tfx_package_inventory_t;
#endif

//Basic package manager used for reading/writing effects files
typedef struct tfx_package_header_s {
	tfxU32 magic_number;                        //Magic number to confirm file format
	tfxU32 file_version;                        //The version of the file
	tfxU32 flags;                               //Any state_flags for the file
	tfxU32 library_version;						//The same value stored in the library so the package can be cheaply polled to find out if the library was updated
	tfxU64 offset_to_inventory;                 //Memory offset for the inventory of files
	tfxU64 user_data1;                          //Any data you might find useful
	tfxU64 user_data2;                          //Any data you might find useful
	tfxU64 reserved3;                           //More reserved space
	tfxU64 reserved4;                           //More reserved space
	tfxU64 reserved5;                           //More reserved space
} tfx_package_header_t;

typedef struct tfx_package_s {
	tfxU32 magic;
	tfx_stream_t file_path;
	tfx_package_header_t header;
	tfx_package_inventory_t inventory;
	tfxU64 file_size;                            //The total file size of the package, should match file size on disk
	tfx_stream file_data;                        //Dump of the data from the package file on disk
	tfxPackageFlags flags;
} tfx_package_t;

//------------------------------------------------------------
//Section: Struct_Types
//------------------------------------------------------------

#ifdef __cplusplus


#endif

typedef struct tfx_attribute_node_s {
	float frame;
	float value;

	tfx_vec2_t left;
	tfx_vec2_t right;

	tfxAttributeNodeFlags flags;
	tfxU32 index;
	tfxU32 uid;

#ifdef __cplusplus
	tfx_attribute_node_s() : frame(0.f), value(0.f), flags(0), index(0) { }
	inline bool operator==(const struct tfx_attribute_node_s &n) { return n.frame == frame && n.value == value; }
#endif
}tfx_attribute_node_t;

typedef struct tfx_depth_index_s {
	tfxParticleID particle_id;
	float depth;
}tfx_depth_index_t;

//One layer an effect's emitters draw on
typedef struct tfx_effect_layer_s {
#ifdef __cplusplus
	tfx_vector_t<tfx_depth_index_t> depth_indexes[2];
#else
	tfx_vector_t depth_indexes[2];
#endif
	tfxU32 layer;
	tfxU32 sprite_index_point;
	tfxU32 layer_offset;						//Where this effect's instances start within the layer of the instance buffer
	tfxU32 gpu_instance_start;					//Where this effect's Run on GPU instances start in the instance buffer
	tfxU32 gpu_instance_count;
	tfxU32 depth_starting_index;
	tfxU32 current_depth_buffer_index;
} tfx_effect_layer_t;

//Used when a effect manager is grouping instances by effect. This way effects can be individually ordered and drawn/not drawn in order however you need
typedef struct tfx_effect_instance_data_s {
	tfxU64 layer_mask;
#ifdef __cplusplus
	tfx_vector_t<tfx_effect_layer_t> layers;	//One per bit of layer_mask in layer order. Entries past layer_count keep their depth lists for reuse
#else
	tfx_vector_t layers;
#endif
	tfxU32 layer_count;
	tfxU32 instance_count;
} tfx_effect_instance_data_t;

typedef struct tfx_face_s {
	int v[3];
} tfx_face_t;

typedef struct tfx_color_ramp_s {
	//These vectors are for sinusoidal color ramp generation (currently unused)
	tfx_vec3_t brightness;
	tfx_vec3_t contrast;
	tfx_vec3_t frequency;
	tfx_vec3_t offsets;
	tfxColorRampFlags flags;
	tfx_color_interpolation_mode interpolation_mode;
}tfx_color_ramp_t;

typedef struct tfx_bitmap_s {
	int width;
	int height;
	int bytes_per_pixel;
	tfx_color_format format;
	int stride;
	tfx_size size;
	tfx_byte *data;
} tfx_bitmap_t;

typedef struct tfx_oscillator_s {
	float frequency;
	float amplitude;
	float offset_x;
	float offset_y;
	tfx_oscillator_type type;
} tfx_oscillator_t;

typedef struct tfx_oscillator_wide_s {
	tfxWideFloat frequency;
	tfxWideFloat amplitude;
	tfxWideFloat offset_x;
	tfxWideFloat offset_y;
} tfx_oscillator_wide_t;

typedef struct tfx_graph_wide_s {
	tfxWideFloat from;
	tfxWideFloat to;
	tfxWideFloat curve1;
	tfxWideFloat curve2;
} tfx_graph_wide_t;

typedef struct tfx_graph_id_s {
	tfx_graph_type type;
	tfxU32 index;
	tfxU32 graph_id;
	tfxKey path_hash;
} tfx_graph_id_t;

typedef struct TFX_ALIGN_AFFIX(16) tfx_graph_s {
	tfx_oscillator_wide_t wide_oscillator;
	tfx_graph_wide_t wide_graph;
	tfx_graph_preset graph_preset;
	tfx_graph_type type;
	tfx_graph_easing_type easing_type;
	tfx_effect_descriptor effector;
	tfxU32 uid_counter;
#ifdef __cplusplus
	tfx_bucket_array_t<tfx_attribute_node_t> nodes;
#else
	tfx_bucket_array_t nodes;
#endif
	tfxU32 index;
	float gamma;
	tfx_oscillator_t oscillator;
	tfxGraphFlags flags;
} tfx_graph_t;

typedef struct tfx_graph_list_s {
#ifdef __cplusplus
	tfx_vector_t<tfx_graph_t> graphs;
#else
	tfx_vector_t graphs;
#endif
	tfx_effect_descriptor_type effect_descriptor_type;
	tfx_color_ramp_t color_ramps;
	tfx_index color_ramp_bitmap_indexes;
} tfx_graph_list_t;

typedef struct tfx_path_nodes_soa_s {
	float *x;
	float *y;
	float *z;
	float *length;
} tfx_path_nodes_soa_t;

//One of the paths a path set spawns on at once
typedef struct tfx_path_slot_s {
	tfxU64 rotation;			//Packed quaternion
	tfxU32 instance;			//slot index + generations * slot count, counts towards maximum_paths. tfxINVALID until the slot starts
	float grid_coord;			//Ordered grid spawning's march along the path
} tfx_path_slot_t;

//The rotated paths one spawn source spawns on: the emitter itself, or one of its effect's user spawn locations
typedef struct tfx_path_set_s {
	tfxU32 generation;			//The user spawn location's generation, tfxINVALID until the set is started
	tfxU32 seed;
	tfxU32 cursor;				//Round robin over the live slots
	tfxU32 live_slots;
	double time;				//Drives stagger and rotation cycles
} tfx_path_set_t;

//Samples taken per catmull-rom span when building the arc length lookup table
#define tfxPATH_ARC_LENGTH_SAMPLES_PER_SPAN 16

typedef struct tfx_path_buffers_s {
#ifdef __cplusplus
	tfx_vector_t<tfx_vec3_t> nodes;
	tfx_vector_t<float> arc_lengths;
#else
	tfx_vector_t nodes;
	tfx_vector_t arc_lengths;
#endif
	tfx_soa_buffer_t node_buffer;
	tfx_path_nodes_soa_t node_soa;
} tfx_path_buffers_t;

typedef tfxU32 tfxAngleStepFlags;

//Splits an angle range into evenly spaced divisions that spawns step through instead of picking a random angle
typedef struct tfx_angle_steps_s {
	tfx_angle_step_distribution distribution;
	tfxU32 divisions;
	float jitter;							//0 to 1 of a division
	tfxAngleStepFlags flags;
} tfx_angle_steps_t;

//One particle's stepped emission angle and its tilt away from the emission direction when tilted (ring and cap)
typedef struct tfx_emission_step_s {
	float angle;
	float sin_tilt;
	float cos_tilt;
	float jitter_cone;						//Cap only: half angle of the random cone jitter scatters the direction in
	bool tilted;
} tfx_emission_step_t;

//Walks the divisions for one spawn batch so the per spawn cost is an increment and a compare, not a divide
typedef struct tfx_angle_step_iterator_s {
	float start;
	float step;
	float half_jitter;
	tfxU32 divisions;
	tfxU32 period;
	tfxU32 position;
	tfxU32 ordinal;
	tfxU32 seed;
	tfxU32 cycle_seed;
	tfx_angle_step_distribution distribution;
} tfx_angle_step_iterator_t;

typedef struct tfx_path_settings_s {
	tfxKey key;
	tfx_str32_t name;
	int node_count;
	int nodes_to_commit;
	tfxEmitterPathFlags flags;
	float rotation_range;
	tfx_angle_steps_t rotation_steps;
	float rotation_pitch;      
	float rotation_yaw;
	tfxU32 maximum_active_paths;
	tfxU32 maximum_paths;
	float rotation_cycle_length;
	float rotation_stagger;
	tfx_vec3_t offset;
	tfx_path_extrusion_type extrusion_type;
	float total_length;						//Derived from the arc length lut, not serialized
} tfx_path_settings_t;

typedef struct tfx_emitter_path_s {
	tfx_path_settings_t settings;
	tfx_path_buffers_t buffers;
	tfxU32 generation;		//Bumped when the slot is freed so a reused slot never matches a ribbon path cache key made for its last occupant
	bool is_free;
} tfx_emitter_path_t;


typedef struct tfx_camera_settings_s {
	tfx_vec3_t camera_position;
	float camera_pitch;
	float camera_yaw;
	float camera_fov;
	float camera_floor_height;
	float camera_isometric_scale;
	bool camera_isometric;
	bool camera_hide_floor;
} tfx_camera_settings_t;

//Only in the editor?
typedef struct tfx_preview_camera_settings_s {
	tfx_camera_settings_t camera_settings;
	tfx_render_view_mode view_mode;
	float effect_z_offset;
	float camera_speed;
	bool attach_effect_to_camera;
	//The light lit layers are previewed and exported under, in radians and linear colors
	float light_yaw;
	float light_pitch;
	float light_intensity;
	tfx_vec3_t light_color;
	tfx_vec3_t sky_color;
	tfx_vec3_t ground_color;
} tfx_preview_camera_settings_t;

//This struct has the settings for recording sprite data frames so that they can be played back as an alternative to dynamic particle updating
typedef struct tfx_sprite_data_settings_s {
	int real_frames;
	int frames_after_compression;
	int current_frame;
	float current_time;
	float animation_length_in_time;
	int frame_offset;
	int extra_frames_count;
	tfxU32 seed;
	tfxAnimationFlags animation_flags;
	tfx_render_view_mode view_mode;
	tfxU32 needs_exporting;
	float max_radius;
	tfxU32 largest_frame;
	float playback_speed;
	float recording_frame_rate;
} tfx_sprite_data_settings_t;

//------------------------------------------------------------

//API structs you can access in various ways to update and render effects in realtime

//Image data for particle shapes. This is passed into your custom ShapeLoader function for loading image textures into whatever renderer you're using
typedef struct tfx_image_data_s {
	//This can be a ptr to the image texture for rendering. You must assign this in your ShapeLoader function
	void *ptr;
	//Index of the image, deprecated, image hash should be used now instead.
	tfxU32 shape_index;
	//Name of the image
	tfx_str256_t name;
	//A hash of the image data for a unique id and which can also be used to see if an image has already been loaded
	tfxU64 image_hash;
	//The size of one frame of the image
	tfx_float32x2_t image_size;
	//Image index refers to any index that helps you look up the correct image to use. this could be an index in a texture array for example.
	tfxU32 image_index;
	//The number of frames in the image, can be one or more
	float animation_frames;
	tfxU32 compute_shape_index;
	//How raw_image_data is encoded and what its channels mean. Set by tfx before shape_loader is called
	tfx_image_format format;
	//use this definition if you need more spefic data to point to the image texture in whatever renderer you're using
	//Just define tfxCUSTOM_IMAGE_DATA before you include timelinefx.h
#ifdef tfxCUSTOM_IMAGE_DATA
	tfxCUSTOM_IMAGE_DATA
#endif // tfxCUSTOM_IMAGE_DATA
} tfx_image_data_t;

typedef struct tfx_force_s {
	//The kind of field this is. Decides how the wave's phase coordinate is derived from particle position.
	tfx_force_type type;
	//The space direction and wave_axis are authored in.
	tfx_force_space space;
	tfxForceFlags flags;
	//Index into library->graphs of this force's own graph list, holding the wave curve. tfxINVALID when
	//the force has no graphs yet. The force owns the list: freed back to library->free_graph_lists when
	//the force is deleted, and deep copied (never index copied) when an emitter is duplicated.
	tfxU32 graph_list_index;
	//Direction of the wind
	tfx_vec3_t direction;
	//The origin point of the force if applicable
	tfx_vec3_t origin;
	//Used for vortex
	tfx_vec3_t axis;
	float strength;
	float radius;
	//Time in milliseconds before the force activates
	float delay;
	union {
		//fluctuation varies the strength around the axis (0 is uniform) in lobes that turn at fluctuation_speed revolutions per second
		struct { float radial_ratio, axial_ratio, fluctuation, fluctuation_speed; tfxU32 fluctuation_lobes, fluctuation_seed; } vortex;
		struct { float speed, thickness; } shockwave;
		struct { tfx_noise_type algorithm; } noise;
	};
} tfx_force_t;

typedef enum {
	tfx_force_resolved_flag_none                                = 0,
	tfx_force_resolved_flag_profile_is_bezier                   = 1 << 0,
	//The field is confined to a sphere about the origin. Noise only: the other types have no unbounded form, so
	//they are dropped at setup when their extent is zero rather than being resolved without one.
	tfx_force_resolved_flag_bounded                             = 1 << 1,
	tfx_force_resolved_flag_fluctuating                         = 1 << 2,
	tfx_force_resolved_flag_location_delay                      = 1 << 3,		//Some locations haven't reached the delay, so each lane checks its own
} tfx_force_resolved_flag_bits;

#define tfxVORTEX_FLUCTUATION_HARMONICS 3
#define tfxMAX_VORTEX_FLUCTUATION_LOBES 8

//A vortex's strength around its axis at one moment: 1 + sum(harmonic_cos[k] * cos(n_k angle) + harmonic_sin[k] * sin(n_k angle)), n_k = lobes + k
typedef struct tfx_vortex_fluctuation_s {
	tfxU32 lobes;
	//Each harmonic's weight with the fluctuation amount, its current turn and its average over the frame already folded in
	float harmonic_cos[tfxVORTEX_FLUCTUATION_HARMONICS];
	float harmonic_sin[tfxVORTEX_FLUCTUATION_HARMONICS];
} tfx_vortex_fluctuation_t;

//The parts of a fluctuation that don't change over time, which tfx__vortex_fluctuation_at turns into the harmonics at any moment
typedef struct tfx_vortex_fluctuation_motion_s {
	tfxU32 lobes;
	float turns_per_second[tfxVORTEX_FLUCTUATION_HARMONICS];
	float phase[tfxVORTEX_FLUCTUATION_HARMONICS];			//Radians
	float weight[tfxVORTEX_FLUCTUATION_HARMONICS];			//The fluctuation amount and the frame average folded in
	float half_frame_seconds;
} tfx_vortex_fluctuation_motion_t;

tfxINTERNAL inline void tfx__vortex_fluctuation_at(const tfx_vortex_fluctuation_motion_t *motion, float active_seconds, tfx_vortex_fluctuation_t *fluctuation) {
	fluctuation->lobes = motion->lobes;
	//Sampled at the middle of the frame so the frame average is centred on it
	const float middle_seconds = active_seconds - motion->half_frame_seconds;
	for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
		float turns = motion->turns_per_second[harmonic_index] * middle_seconds;
		//Wrapped before it becomes an angle so a long running effect keeps its precision
		turns -= floorf(turns);
		const float angle = turns * tfxPI2 + motion->phase[harmonic_index];
		fluctuation->harmonic_cos[harmonic_index] = motion->weight[harmonic_index] * cosf(angle);
		fluctuation->harmonic_sin[harmonic_index] = motion->weight[harmonic_index] * sinf(angle);
	}
}

//A fluctuation turned from a location's time in milliseconds, as an at_location fluctuation row holds it
typedef struct tfx_vortex_fluctuation_turns_s {
	float turns_per_millisecond[tfxVORTEX_FLUCTUATION_HARMONICS];
	float turn_offset[tfxVORTEX_FLUCTUATION_HARMONICS];		//Each harmonic's turn at location time 0, with the phase, delay and half frame folded in
	float weight[tfxVORTEX_FLUCTUATION_HARMONICS];
} tfx_vortex_fluctuation_turns_t;

tfxINTERNAL inline void tfx__vortex_fluctuation_turns(const tfx_vortex_fluctuation_motion_t *motion, float delay, tfx_vortex_fluctuation_turns_t *turns) {
	for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
		turns->turns_per_millisecond[harmonic_index] = motion->turns_per_second[harmonic_index] * 0.001f;
		const float turn_offset = motion->phase[harmonic_index] / tfxPI2 - motion->turns_per_second[harmonic_index] * (delay * 0.001f + motion->half_frame_seconds);
		turns->turn_offset[harmonic_index] = turn_offset - floorf(turn_offset);
		turns->weight[harmonic_index] = motion->weight[harmonic_index];
	}
}

//One location's harmonics for one fluctuating vortex, kept while the particle loop stays on that location
typedef struct tfx_location_fluctuation_s {
	tfxU32 local_id;
	tfx_vortex_fluctuation_t fluctuation;
} tfx_location_fluctuation_t;

//Struct that gets written outside of the particle loop that calculates various things based on the
//force type and space (emitter, effect world)
typedef struct tfx_force_resolved_s {
	tfxWideFloat axis_x, axis_y, axis_z;
	//Centre of the force field
	tfxWideFloat origin_x, origin_y, origin_z;
	tfxWideFloat strength;
	//Reciprocal of the distance the profile graph spans
	tfxWideFloat falloff_scale;
	//Union for vortex and shockwave forces
	union {
		//reference is angle zero about the axis and reference_turn is axis x reference; scalar since only a fluctuating vortex reads them
		struct {
			tfxWideFloat radial_ratio, axial_ratio;
			float reference[3], reference_turn[3];
			tfx_vortex_fluctuation_t fluctuation;
			tfx_vortex_fluctuation_turns_t turns;		//At user spawn locations, where each location works out its own fluctuation
		} vortex;
		//How far the wave's leading edge has travelled this frame. Resolved from speed and the effect clock at
		//setup so the inner loop never touches a clock.
		//A location's front is front + front_speed * its location time, and it dies past radius
		struct { tfxWideFloat front, front_speed, radius; } shockwave;
		struct { tfx_noise_type algorithm; } noise;
	};
	const tfx_graph_wide_t *profile;
	tfxU32 flags;
	float location_delay;			//At user spawn locations: the delay, waited out from each particle's location time
} tfx_force_resolved_t;

//An attract, vortex or shockwave force resolved once per emitter per tick, before the CPU widens it or the GPU packs it
typedef struct tfx_resolved_position_force_s {
	tfx_vec3_t origin;
	tfx_vec3_t axis;
	float strength;
	float falloff_scale;
	float front;						//Timed per location: where the front is at location time 0
	float front_speed;					//Timed per location: per millisecond of location time
	float front_radius;					//Timed per location: where the wave dies
	float radial_ratio;
	float axial_ratio;
	float reference[3];
	float reference_turn[3];
	tfx_vortex_fluctuation_t fluctuation;
	tfx_vortex_fluctuation_motion_t fluctuation_motion;	//Timed per location: instead of fluctuation
	tfx_graph_t *profile_graph;
	tfxU32 flags;						//tfx_force_resolved_flag_bits
} tfx_resolved_position_force_t;

//A noise force resolved once per emitter per tick, shared by the CPU control setup and the GPU force rows
typedef struct tfx_resolved_noise_force_s {
	tfx_vec3_t origin;
	float strength;
	float falloff_distance;				//0 for an unbounded field, which also leaves origin and profile_graph unset
	tfx_graph_t *profile_graph;
} tfx_resolved_noise_force_t;

typedef struct tfx_global_force_state_s {
	tfx_global_force_info_t info;
	tfxU32 generation;
	double age;							//Active side only: milliseconds since add or last tfx_TriggerGlobalForce
	bool occupied;
	bool retrigger;						//Requested side only: reset active age to 0 on next tfx__apply_global_forces
} tfx_global_force_state_t;

//Scalar mirror of a resolved global position force so CPU widening and GPU row packing share exact tick state
typedef struct tfx_resolved_global_force_scalar_s {
	tfx_global_force_type type;
	tfx_vec3_t origin;
	tfx_vec3_t axis;
	float strength;
	float falloff_scale;
	float front;
	float radial_ratio;
	float axial_ratio;
	float reference[3];
	float reference_turn[3];
	tfx_vortex_fluctuation_t fluctuation;
	float profile[4];
	tfxU32 flags;						//tfx_force_resolved_flag_bits
} tfx_resolved_global_force_scalar_t;

typedef struct tfx_particle_emitter_properties_s {
	//When aligning the billboard along a vector, you can set the type of vector that it aligns with
	tfx_vector_align_type vector_align_type;
	//The rotation of particles when they spawn, or behave overtime if tfxAlign is used
	tfxAngleSettingFlags angle_settings;
	//Should particles emit towards the center of the emitter or away, or in a specific direction
	tfx_emission_direction emission_direction;
	//Where the noise algorithm lived before it became a force. Read only by tfx__migrate_legacy_noise_to_force, which
	//turns it into a noise force and clears it, so on any loaded emitter this is tfxNoNoise.
	tfx_noise_type noise_algorithm;
	//How particles should behave when they reach the end of the line
	tfx_line_traversal_end_behaviour end_behaviour;
	//The amount of drag that particles have. 0 is the default which is no drag and standard legacy tfx kinetic behaviour
	float drag_half_life;
	//Added to the drag rate per particle, drawn from [0, variation] by hashing the particle uid. Stored as a
	//rate rather than as the frame coefficients because those are non-linear in the rate - see
	//tfx__drag_frame_coefficients.
	float drag_variation;
	//Splits the accumulated medium velocity (noise, and later the force list) against the particle's direction of travel.
	float noise_speed_bias;
	//Speed the particle is launched at along its emission normal, applied once at spawn. Under the
	//acceleration model the velocity graph can only build speed up over time, so this is the only way to
	//start a particle at full speed and let drag take it away again.
	float spawn_impulse;
	//Added to spawn_impulse per particle, drawn from [0, variation] by hashing the particle uid rather
	//than by storing a per particle magnitude - see tfxSPAWN_IMPULSE_HASH_AXIS.
	float spawn_impulse_variation;
	//World units travelled per extra particle, for trails. 0 spawns nothing extra
	float spawn_distance_spacing;
	//Caps the extra particles per second the spacing can add, 0 for no limit. GPU emitters always have one so their ring can be sized
	float spawn_distance_max_rate;
	//Steps the emission direction across (fan) or around (ring) the emission range instead of spreading it randomly.
	//Only used by Point emitters and the Specified emission direction.
	tfx_angle_steps_t emission_steps;
	//Steps the random roll range of camera facing particles instead of picking a random angle
	tfx_angle_steps_t roll_steps;
	//Maximum of 8 forces per emitter. The list is an unordered set - every force is a velocity field summed
	//into one accumulator, so entry order cannot change the result and there is no reordering to author.
	tfx_force_t forces[tfxMAX_FORCES];
	//How many entries of forces[] are populated. Slots at or past this index are ignored, not inspected.
	tfxU32 force_count;
} tfx_particle_emitter_properties_t;

typedef struct tfx_shared_emitter_properties_s {
	//Animation frame rate
	float frame_rate;
	//The start frame index of the animation
	float start_frame;
	//Point, area, ellipse emitter etc.
	tfx_emission_type emission_type;
	//The number of rows/columns/ellipse/line points in the grid when spawn on grid flag is used
	tfx_vec3_t grid_points;
	//Can this be removed if we're using the image hash now?
	tfxU32 image_index;
	//The shape being used for all particles spawned from the emitter
	tfxKey image_hash;
	//When single flag is set, spawn this amount of particles in one go
	tfxU32 spawn_amount;
	//When single flag is set, spawn this variable amount of particles in one go
	tfxU32 spawn_amount_variation;
	//If single shot flag is set then you can limit how many times it will loop over it's overtime graphs before expiring
	tfxU32 single_shot_limit;
	//Particles spawned after the single burst, tapering off to nothing over single_decay_time. 0 turns the tail off
	tfxU32 single_decay_amount;
	//Milliseconds the decay tail lasts after the single burst
	float single_decay_time;
	//Exponent of the tail's falloff: 0 is a constant rate, 1 linear and higher values drop away faster at the start
	float single_decay_shape;
	//When relative position is set you can create a lag between the particle position and the emitter position base on the particle age
	//When the emission type is shared emitter then this is the hash of the shared emitter.
	tfxKey paired_emitter_hash;
	//Layer of the effect manager that the particle is added to
	tfxU32 layer;
	//Per axis rate that the emitter's shared noise offset travels through the field, in field units per second.
	//Derived from the emitter age rather than accumulated so it is frame rate independent and wraps with loop_length.
	tfx_vec3_t base_noise_step;
	//The amount to vary the noise offset per particle when they spawn
	float noise_offset_variation;
	//Bitmap emission: the library's spawn map. The rest are the editor's bake settings, kept so it can bake again
	tfxKey spawn_map_hash;
	tfxKey spawn_map_source_hash;
	tfxU32 spawn_map_source_frame;
	tfxU32 spawn_map_resolution;
	tfxU32 spawn_map_threshold;
	tfxU32 spawn_map_channel;
} tfx_shared_properties_t;

typedef struct tfx_ribbon_bucket_info_s {
	tfxU32 segment_count;
	tfxU32 tessellation;			//Subdivisions across the width, only used by tfxRibbonShader_half_pipe, see tfx__ribbon_effective_tessellation
} tfx_ribbon_bucket_info_t;

typedef struct tfx_ribbon_emitter_properties_s {
	tfx_ribbon_bucket_info_t bucket_info;
	tfx_vec3_t fixed_angle_normal;
	tfxRibbonBucketComputeShaderType angle_type;
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	tfx_noise_type noise_algorithm;
	tfxU32 noise_octaves;
	float lag_time;
	float alpha_threshold;			//Cutout threshold when the emitter's layer writes depth
	tfxU32 lighting;				//[wrap unorm8 << 16 | roundness unorm8 << 8 | tfx_ribbon_normal_mode], used on a lit layer
} tfx_ribbon_emitter_properties_t;

//Stores the most recent parent effect (with global attributes) spawn control values to be applied to sub emitters.
typedef struct tfx_parent_spawn_controls_s {
	float life;
	float size_x;
	float size_y;
	float velocity;
	float spin;
	float pitch_spin;
	float yaw_spin;
	float intensity;
	float splatter;
	float weight;
}tfx_parent_spawn_controls_t;

typedef struct tfx_common_state_properties_s {
	float loop_length;
	float max_life;
	tfxU32 gpu_capacity_override;		//Set by tfx_SetTemplateEmitterGPUCapacity, 0 uses the estimate
	tfxU32 gpu_key;						//Set by tfx_SetTemplateEmitterGPUKey, copied into the emitter's dispatches
	float end_frame;
	float delay_spawning;
	float image_frame_rate;
	tfxIndex graph_list_index;
	tfxIndex transform_index;
	tfxIndex path_attributes;
	tfxIndex morph_path_attributes;
	tfxIndex property_index;
	tfxIndex shared_index;
	tfxIndex gpu_group_index;
	tfxIndex gpu_property_index;
	tfxKey ribbon_bucket_id;		 //For spawn on ribbon emission type and storing the last known position of the particle
	tfx_image_data_t *image;
	tfx_vec3_t angle_offsets;
	tfxEmitterControlProfileFlags control_profile;
	tfxParticleEmitterFlags property_flags;
	tfxSharedEmitterFlags shared_flags;
} tfx_common_state_properties_t;

//This is a struct that stores an emitter state that is currently active in a effect manager.
//Todo: maybe split this up into static variables that stay the same (they're just properties copied from the emitter in the library
//      and dynamic variables that change each frame.
//How many spawns a user spawn location has made for one emitter, stale once the slot's generation moves on
typedef struct tfx_location_spawn_ordinal_s {
	tfxU32 generation;
	tfxU32 ordinal;
} tfx_location_spawn_ordinal_t;

typedef struct TFX_ALIGN_AFFIX(16) tfx_particle_emitter_state_s {
	tfx_common_state_properties_t state_properties;

	//State data
	double age;
	double oscillator_time;
	double amount_remainder;
	double spawn_quantity;
	double qty_step_size;
	double qty_frame_length;					//The update length amount_remainder and qty_step_size were measured in, milliseconds
	tfx_vec3_t handle;
	//Position, scale and rotation values
	tfx_vec3_t local_position;						
	tfx_vec3_t world_position;					
	tfx_vec3_t captured_position;	
	tfx_quaternion_t captured_rotation;
	tfx_quaternion_t rotation;
	//Camera facing rotation latched once at creation, the transform graphs turn the emitter inside it every frame
	tfx_quaternion_t creation_rotation;
	tfx_vec3_t user_spawn_offset;					//Where the emitter sits relative to its effect's own position, which every user spawn location carries

	//Indexes
	tfxIndex parent_index;
	tfxIndex info_index;
	tfxIndex sprites_index;
	tfxIndex seed_index;
	tfxIndex spawn_locations_index;    //For other_emitter emission type and storing the last known position of the particle
	tfxIndex other_emitter_index;      //For other_emitter emission type, this in the index of the other emitter in the effect manager
	tfxIndex particles_index;

	tfxU32 sprites_count;
	tfxU32 layer;						//Cached when the effect builds its emitters, so a live edit can't move it out of step with layer_slot
	tfxU32 layer_slot;					//The emitter's entry in its effect's instance_data.layers

	tfx_effect_descriptor source_emitter;
	tfx_library library;

	//Control Data (May change frame by frame
	tfx_vec3_t grid_coords;
	float user_spawn_amount_phase;					//Where the spawn sharing starts scanning, moved on every update so the locations take turns
	tfx_vec3_t grid_direction;
	tfx_vec3_t emitter_size;
	float emission_alternator;
	//Total particles this emitter has spawned since it started. Feeds the particle uid, so it must keep
	//counting across frames rather than restarting each one.
	tfxU32 spawn_counter;
	float single_decay_age;							//Milliseconds since the single burst, drives the decay tail
	tfxEmitterStateFlags state_flags;
	tfxU32 ribbon_spawn_cursor;						//Spawn on ribbon: the ribbon the next particle spawns on
	tfxU32 path_slot_count;							//Slots per path set, path_slots holds this many for each set
#ifdef __cplusplus
	tfx_vector_t<tfx_location_spawn_ordinal_t> location_spawn_ordinals;	//Indexed by user spawn location slot
	tfx_vector_t<tfx_path_set_t> path_sets;			//[0] is the emitter's own, [1 + slot] a user spawn location's
	tfx_vector_t<tfx_path_slot_t> path_slots;
#else
	tfx_vector_t location_spawn_ordinals;
	tfx_vector_t path_sets;
	tfx_vector_t path_slots;
#endif
} tfx_particle_emitter_state_t;

//This is a struct that stores an effect state that is currently active in a effect manager.
typedef struct TFX_ALIGN_AFFIX(16) tfx_effect_state_s {
	//State data that can change every frame
	tfx_quaternion_t rotation;
	double age;			//Tracks the age with the effect loop
	double total_age;	//Tracks the overal age of the effect
	double oscillator_time;
	float timeout_counter;
	float timeout;
	tfx_vec3_t handle;
	tfxEffectPropertyFlags effect_flags;
	tfxEmitterStateFlags state_flags;
	float loop_length;
	float held_age;		//ms on the effect's clock before any loop wrap, read while tfxEffectStateFlags_hold_age is set
	//Position, scale and rotation values
	tfx_vec3_t translation;
	tfx_vec3_t local_position;
	tfx_vec3_t world_position;
	tfx_vec3_t captured_position;
	tfx_vec3_t local_rotations;

	tfx_library library;
	tfx_effect_descriptor source_effect;
	tfxIndex graph_list_index;
	tfxIndex transform_index;

	//User Data
	void *user_data;

	//Spawn controls
	tfx_parent_spawn_controls_t spawn_controls;		//The global graphs sampled each update, times spawn_multipliers
	tfx_parent_spawn_controls_t spawn_multipliers;	//Set by the host through the tfx_SetEffect*Multiplier functions
	float amount_multiplier;						//tfx_SetEffectAmountMultiplier, 1 is no change, 0 holds spawning without expiring
	tfx_vec3_t emitter_size;
	float stretch;
	float noise;
	float overall_scale;
	float noise_base_offset;
	float hue;							//Turns this update, the global hue graph plus hue_offset
	float hue_offset;					//Turns, set by tfx_SetEffectHue
	tfxU32 sort_passes;
	tfxU32 active_emitters;
	tfxU32 spawning_emitters;			//Emitters with nothing alive that could still spawn. None means an effect with nothing alive is finished
	tfxU32 sort_key;
	tfxU32 gpu_key;						//tfx_SetEffectGPUKey, tfxINVALID uses each emitter's template key

	//Any bookmarks that exist in the effect
	float bookmarks[tfxMAX_BOOKMARKS];
	tfxU8 bookmarks_crossed;

	//When organising instance_data per effect this is the index to the sprite buffers containing all the effects.
	tfx_effect_instance_data_t instance_data;

	//The emitters within this effect.
#ifdef __cplusplus
	tfx_vector_t<tfxU32> emitter_indexes[2];
#else
	tfx_vector_t emitter_indexes[2];
#endif
	tfxU32 emitter_start_size;

	//Owned by the effect slot rather than the effect so it survives the effect expiring and gets reused with the slot
	struct tfx_user_spawn_locations_s *user_spawn_locations;
	float lod_position;					//segment + t across the LoD nodes this tick, negative when LoD is off or the effect spawns at user locations
	tfxU32 lod_held_emitters;			//Emitters with nothing alive that LoD is holding back this update, which keep the effect from timing out

} tfx_effect_state_t;

tfxINTERNAL inline bool tfx__emitter_uses_global_forces(const tfx_effect_state_t &effect, const tfx_particle_emitter_state_t &emitter) {
	if (effect.state_flags & tfxEffectStateFlags_override_global_forces) {
		return (effect.state_flags & tfxEffectStateFlags_enable_global_forces) != 0;
	}
	return (emitter.state_properties.property_flags & tfxEmitterPropertyFlags_enable_global_forces) != 0;
}

#define tfxRIBBON_START_INDEX_MASK 0x00FFFFFF
#define tfxRIBBON_FLAGS_SHIFT 24

typedef struct tfx_ribbon_s {	//48 bytes
	tfx_vec3_t position;
	tfxU32 age_width;						//Normalised age as a unorm16 in the low half, width as a half float in the high half
	tfxU64 quaternion;
	tfxU32 start_index_flags;				//Segment start index in the low 24 bits (tfxRIBBON_START_INDEX_MASK when invalid), tfx_ribbon_flag_bits in the top 8
	tfxU32 emitter_index_phase_seed;		//GPU emitter index in the low 16 bits, phase offset seed in the high 16
	tfxU32 texture_indexes;
	tfxU32 intensity_gradient_map;			//Multiplier for the color of the ribbon
	tfxU32 curved_alpha;					//Sharpness and dissolve amount value for fading the image
	tfxU32 scale;							//The parent effect's overall_scale as a half float in the low 16 bits, applied to the path segments. The hue overtime plus the effect hue in turns as a half float in the high 16
} tfx_ribbon_t;

tfxINTERNAL inline tfxU32 tfx__ribbon_start_index(const tfx_ribbon_t &ribbon) {
	tfxU32 start_index = ribbon.start_index_flags & tfxRIBBON_START_INDEX_MASK;
	return start_index == tfxRIBBON_START_INDEX_MASK ? tfxINVALID : start_index;
}

tfx__static_assert(sizeof(tfx_ribbon_t) == 48);

typedef struct tfx_ribbon_soa_s {
	tfx_ribbon_t *ribbon_instances;
	float *age;
	float *max_age;
	float *random_age;
	float *image_frame;
	tfxU32 *path_index;
	tfxU32 *single_loop_count;
	tfxU32 *uid;
} tfx_ribbon_soa_t;

//A lag ring is a block in its bucket's segments: a header row, a position row per sample, then a row per two packed quaternions
#define tfxRIBBON_LAG_RING_MIN_SIZE_LOG2 4
#define tfxRIBBON_LAG_RING_MAX_SIZE_LOG2 8
#define tfxRIBBON_LAG_RING_SIZE_CLASSES (tfxRIBBON_LAG_RING_MAX_SIZE_LOG2 - tfxRIBBON_LAG_RING_MIN_SIZE_LOG2 + 1)

tfxINTERNAL inline tfxU32 tfx__ribbon_lag_block_rows(tfxU32 ring_size) {
	return 1 + ring_size + ring_size / 2;
}

typedef struct tfx_gpu_ribbon_emitter_s {
	tfxU64 quaternion;
	tfxU32 lookup_offset;
	tfxU32 angle_type;						//[lighting << 8 | tfx_ribbon_compute_shader_type]
	tfx_vec3_t position;
	float age;
	tfx_vec3_t captured_position;
	tfxU32 morph_segment_start_index;		//Start of the morph target path's samples in the same bucket as the static block, tfxINVALID when not morphing
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	tfx_vec3_t fixed_angle_normal;
	//[sample count in the low 24 bits, the noise algorithm and octaves in the top 8]. Packed so that
	//start_frame_index fits without growing the struct: std430 rounds it to 16 for the vec3s where C++ rounds
	//to 8, and the two only agree while the whole thing stays a multiple of 16.
	tfxU32 sample_count_noise;
	tfxU32 start_frame_index;
	float lag_time;							//0 when the emitter isn't lagging, which is the only thing the kernel checks before reading lag_block
	tfxU32 lag_block;						//The lag ring's header row in the bucket's segments, see tfx__update_ribbon_lag_ring
	float alpha_threshold;
} tfx_gpu_ribbon_emitter_t;

//Size must agree with the shader struct size
tfx__static_assert(sizeof(tfx_gpu_ribbon_emitter_t) == 96);
//The fixed bindings in timelinefx.slang load these by offset
tfx__static_assert(offsetof(tfx_gpu_ribbon_emitter_t, angle_type) == 12 && offsetof(tfx_gpu_ribbon_emitter_t, alpha_threshold) == 92);

//---- GPU compute particle buffer management ----

//Per-tick spawn record used by the ring tracking to drive deterministic head bumping.
//Particle life is fixed at spawn, so each batch knows exactly when its longest lived particle dies.
typedef struct tfx_gpu_spawn_tracking_s {
	double expire_ms;		//Once the ring time before a tick reaches this, every particle in the batch died in the tick before it
	tfxU32 particle_count;
	float life_spread_ms;	//Longest minus shortest remaining life, so the first particle dies at expire_ms - life_spread_ms
} tfx_gpu_spawn_tracking_t;

typedef enum {
	tfxEmitterTip_no_gpu_ring = 1 << 0,
	tfxEmitterTip_dropped_spawns = 1 << 1,
	tfxEmitterTip_gpu_on_cpu = 1 << 2,
} tfx_emitter_tip_bits;

typedef enum {
	tfxGPUGroupFlags_none = 0,
	tfxGPUGroupFlags_has_written = 1 << 0,			//Written into the instance buffer of a previous fetch, so it can interpolate
	tfxGPUGroupFlags_updated_this_tick = 1 << 1,
	tfxGPUGroupFlags_warmed_bank = 1 << 2,			//The bank still held the warmup's particles when the tick started
	tfxGPUGroupFlags_drop_tip_checked = 1 << 3,		//So later drops skip the stage's tip lookup
} tfx_gpu_group_flag_bits;

typedef tfxU32 tfxGPUGroupFlags;

//One GPU particle ring per emitter instance, a fixed range of the stage's pool. Freed with its emitter, which
//outlives every particle it spawned.
typedef struct tfx_gpu_particle_group_s {
	tfxU32  emitter_index;				//tfxINVALID while the group is in the free list
	tfxU32  property_index;
	tfxU32  base;						//First pool slot of the ring
	tfxU32  capacity;					//0 when the pool had no room, the emitter then drops every spawn
	tfxU32  head;						//Ring slot of the oldest particle
	tfxU32  tail;						//Ring slot the next spawn goes in
	tfxU32  current_size;
	tfxU32  layer;
	tfxU32  sort_key;					//The effect's, see tfx_SetEffectSortKey
	void   *pool_block;					//The remote allocation that holds the range
	double  time_ms;					//Only advances on ticks that update the emitter, so effects warming up can't bump it
	//Running totals that are allowed to wrap, only the difference between two readings is used
	tfxU32  bumped_total;
	tfxU32  spawned_total;
	tfxU32  window_bumped_total;		//bumped_total on the first tick since the last fetch
	tfxU32  written_bumped_total;		//The totals and instance start at the last fetch, so captured_index can find each particle
	tfxU32  written_spawned_total;
	tfxU32  written_instance_start;
	tfxU32  instance_start;				//Where ring position 0 goes in the instance buffer, from the last tick's layout
	tfxU32  upload_offset;				//This tick's rows in the stage's spawn upload arrays
	tfxU32  upload_count;
	tfxU32  removed_spawn_count;		//This tick's spawns the spawner flagged removed, so the bank's live count needs no walk
	tfxU64  dropped_spawns;				//Spawns refused because the ring was full
	float   dropped_update_length;		//The longest update, in milliseconds, that dropped spawns
	struct tfx_spawn_work_entry_s *generated_spawn;	//Set for a tick whose spawns the kernel generates, until tfx__record_gpu_groups writes their block
	tfxGPUGroupFlags flags;
	//Tracking ring: one entry per update tick that spawned anything, grows if it fills
#ifdef __cplusplus
	tfx_vector_t<tfx_gpu_spawn_tracking_t> tracking;
	tfx_vector_t<tfx_gpu_particle_tick_t> ticks;	//Every tick since the last fetch
#else
	tfx_vector_t tracking;
	tfx_vector_t ticks;
#endif
	tfxU32  tracking_head;				//Index of the oldest valid tracking entry
	tfxU32  tracking_count;				//Number of valid entries currently in the tracking ring
} tfx_gpu_particle_group_t;

typedef struct tfx_gpu_group_order_s {
	tfxU64 layer_and_sort_key;
	tfxU32 parent_index;
	tfxU32 group_index;
} tfx_gpu_group_order_t;

//One sort key's GPU instances on a layer, from the last layout
typedef struct tfx_gpu_key_range_s {
	tfxU32 sort_key;
	tfxU32 start;
	tfxU32 count;
} tfx_gpu_key_range_t;

typedef struct tfx_gpu_pack_work_entry_s {
	struct tfx_stage_s *pm;
	tfxU32 group_index;
	tfxU32 pushes_batch;				//The pack measures the tick's expiry and pushes its one tracking batch
} tfx_gpu_pack_work_entry_t;

//WebGPU's default storage binding offset alignment, and the worst case on OpenGL and Vulkan
#define tfxGPU_SECTION_ALIGNMENT 256

//These are std430 layouts the shader mirrors
tfx__static_assert(sizeof(tfx_gpu_particle_hot_t) == 32);
tfx__static_assert(sizeof(tfx_gpu_particle_cold_t) == 64);
tfx__static_assert(sizeof(tfx_gpu_particle_noise_t) == 16);
tfx__static_assert(sizeof(tfx_gpu_particle_spawn_t) == 112);
tfx__static_assert(sizeof(tfx_gpu_particle_push_t) == 64);
tfx__static_assert(sizeof(tfx_gpu_particle_tick_t) == 64);
//Force rows follow the tick records in one array, read through a second view of the same buffer
tfx__static_assert(sizeof(tfx_gpu_particle_force_t) == sizeof(tfx_gpu_particle_tick_t));
tfx__static_assert(sizeof(tfx_gpu_particle_vortex_fluctuation_t) == sizeof(tfx_gpu_particle_force_t));
tfx__static_assert((int)tfxGPUForceType_wind == (int)tfxForceWind && (int)tfxGPUForceType_attract == (int)tfxForceAttract && (int)tfxGPUForceType_vortex == (int)tfxForceVortex && (int)tfxGPUForceType_shockwave == (int)tfxForceShockwave && (int)tfxGPUForceType_noise == (int)tfxForceNoise);
tfx__static_assert(tfxVORTEX_FLUCTUATION_HARMONICS == 3);
tfx__static_assert(sizeof(tfx_gpu_particle_dispatch_t) == 128);
//Spawn blocks, runs and multipliers are rows of the tick array too
#define tfxGPU_SPAWN_BLOCK_ROWS 5
tfx__static_assert(sizeof(tfx_gpu_spawn_block_t) == tfxGPU_SPAWN_BLOCK_ROWS * sizeof(tfx_gpu_particle_tick_t));
tfx__static_assert(sizeof(tfx_gpu_spawn_run_t) == sizeof(tfx_gpu_particle_tick_t));
tfx__static_assert(sizeof(tfx_gpu_spawn_multipliers_t) == sizeof(tfx_gpu_particle_tick_t));
tfx__static_assert(sizeof(tfx_gpu_spawn_location_t) == 32);
//---- end GPU compute particle buffer management ----

typedef struct TFX_ALIGN_AFFIX(16) tfx_ribbon_emitter_state_s {
	//State data
	double age;
	double oscillator_time;
	double amount_remainder;
	double spawn_quantity;
	double qty_step_size;
	double qty_frame_length;					//The update length amount_remainder and qty_step_size were measured in, milliseconds
	float frame;
	tfx_vec3_t handle;
	tfxRibbonEmitterFlags ribbon_property_flags;
	//Position, scale and rotation values
	tfx_vec3_t local_position;
	tfx_vec3_t world_position;
	tfx_vec3_t captured_position;
	tfx_vec3_t local_rotations;
	tfx_quaternion_t rotation;
	//Camera facing rotation latched once at creation, the transform graphs turn the emitter inside it every frame
	tfx_quaternion_t creation_rotation;

	tfx_common_state_properties_t state_properties;
	tfxIndex seed_index;
	tfxIndex parent_index;
	tfxIndex info_index;
	tfxIndex spawn_locations_index;					//For other_emitter emission type and storing the last known position of the particle

	tfxRibbonEmitterStateFlags state_flags;

	tfxU32 segment_count;
	tfxU32 active_ribbons;
	float user_spawn_amount_phase;					//Where the spawn sharing starts scanning, moved on every update so the locations take turns
	tfxU32 spawn_ordinal;						//Spawns made so far, drives the stepped angle distributions
	float single_decay_age;							//Milliseconds since the single burst, drives the decay tail
	tfx_effect_descriptor source_ribbon;
	tfx_library library;

#ifdef __cplusplus
	tfx_vector_t<tfxU32> ribbon_indexes[2];
	tfx_vector_t<tfx_location_spawn_ordinal_t> location_spawn_ordinals;	//Indexed by user spawn location slot
#else
	tfx_vector_t ribbon_indexes[2];
	tfx_vector_t location_spawn_ordinals;
#endif

	//Control Data
	tfxKey ribbon_bucket_id;
	tfxU32 static_segment_start_index;				//For static paths so that we only have to build the ribbon once for all instances of it.
	tfxU32 morph_segment_start_index;				//Second block of samples for the morph target path, stored at the same density as the static block
	tfxU32 stored_sample_count;						//Path samples stored for this emitter, segment_count * samples_per_segment
	tfxU32 samples_per_segment;						//Derived from the clip size graph, see tfx__get_ribbon_samples_per_segment
	tfx_vec3_t emitter_size;

	//The lag ring, see tfx__update_ribbon_lag_ring
	tfx_quaternion_t lag_previous_rotation;
	float lag_since_commit;							//Milliseconds from the newest commit to this update
	float lag_interval;								//Milliseconds between commits
	float lag_ring_time;							//The lag_time the ring was sized for
	tfxU32 lag_block_start;							//Header row in the bucket's segments, tfxINVALID when there's no ring
	tfxU32 lag_ring_size_log2;
	tfxU32 lag_newest;
	tfxU32 lag_count;
} tfx_ribbon_emitter_state_t;

enum tfx_bookmark_flag_bits {
	tfxBookmarkFlags_none = 0,
	tfxBookmarkFlags_play_start = 1 << 0,		//Start and end flags for bookmarks that the editor can use to loop between
	tfxBookmarkFlags_play_end = 1 << 1,
};

//A named point on an effect's timeline, in milliseconds from the start of the effect with warmup excluded.
//A time of zero means the slot is unused: the authoring UI cannot produce a bookmark at 0ms.
typedef struct tfx_bookmark_s {
	float time;
	tfxBookmarkFlags flags;
	tfx_str64_t name;
} tfx_bookmark_t;

//An tfx_effect_descriptor_t can either be an effect which stores effects and global graphs for affecting all the attributes in the emitters,
//an emitter which spawns all of the particles or a ribbon for spawning ribbon segments.
//This is only for library storage, when using to update each frame aspects of this are copied to tfx_effect_state_t, tfx_particle_emitter_state_t and tfx_ribbon_emitter_state_t for realtime updates
typedef struct tfx_effect_descriptor_s {
	tfxU32 magic;
	//Name of the effect
	tfx_str64_t name;
	//The path of the effect in the library
	tfx_str512_t path;
	//Every effect and emitter in the library gets a unique id
	tfxU32 uid;
	//Index to sprite data settings stored in the effect library. 
	tfxIndex sprite_data_settings_index;
	//Index to preview camera settings stored in the effect library. Would like to move this at some point
	tfxIndex preview_camera_settings;
	//The current state of the effect/emitter used in the editor only at this point
	tfxEmitterStateFlags state_flags;
	//Is this an tfxEffectType or tfxEmitterType
	tfx_effect_descriptor_type type;
	//The index within the library that this exists at
	tfxIndex library_index;
	//A hash of the directory path to the effect ie Flare/spark, and also a UID for the effect/emitter
	tfxKey path_hash;
	//Pointer to the immediate parent
	tfx_effect_descriptor parent;

	//All the below fields will be used by the effect/emitter states when added to a effect manager
	tfx_common_state_properties_t state_properties;

	//The amount of time that the effect warms up before rendering. Only relevant for effects.
	float warmup_time;	//Measured in millisecs
	float lod_distances[3];	//Where LoD nodes 1 to 3 sit, ascending. Node 0 is always at distance 0
	tfxU32 gpu_location_count;		//Set by tfx_SetTemplateGPUCapacityForLocations, multiplies its GPU emitters' estimated capacity. 0 is one location
	float gpu_sizing_update_rate;	//tfx_SetGPUSizingUpdateRate when tfx_GetTemplateGPUPoolSlots last sized the template, so its rings match. 0 uses the global

	tfxU32 gpu_lookup_offset;

	tfxRibbonEmitterFlags ribbon_flags;
	//Flags specific to effects
	tfxEffectPropertyFlags effect_flags;
	//Offset of emitters and effects
	tfx_vec3_t emitter_handle;
	//When not using insert sort to guarantee particle order, sort passes offers a more relaxed way of ordering particles over a number of frames.
	//The more passes the more quickly ordered the particles will be but at a higher cost
	tfxU32 sort_passes;
	//Base noise offset random range so that noise patterns don't repeat so much over multiple effects
	float noise_base_offset_range;
	//Bookmarks are user defined times that mark certain points within an effect.
	tfx_bookmark_t bookmarks[tfxMAX_BOOKMARKS];
	//Custom user data, can be accessed in callback functions
	void *user_data;
	void(*update_callback)(tfx_stage pm, tfxEffectID effect_index);
	//A link to the library that this effect/emitter belongs to
	tfx_library library;
	tfxU32 version;

	//List of children if this is a folder, or list of particle/ribbon emitters
#ifdef __cplusplus
	tfx_vector_t<tfx_effect_descriptor> children;
#else
	tfx_vector_t children;
#endif
} tfx_effect_descriptor_t;

typedef struct tfx_paired_emitter_s {
    tfx_effect_descriptor src_emitter;
    tfx_effect_descriptor dst_emitter;
} tfx_paired_emitter_t;

typedef struct tfx_unique_sprite_id_s {
	tfxU32 uid;
	tfxU32 age;
	tfxU32 property_index;
}tfx_unique_sprite_id_t;

//These all point into a tfx_soa_buffer_t, initialised with InitParticleSoA. 
//Max Current Bandwidth: 128 bytes in total.
//Half floats for the spawn-time constant fields were tried and
//measured no faster than full floats even with a SIMD software converter, so they stay as floats.
//Note that not all of these are used, it will depend on the emitter and which attributes it uses. So to save memory,
//when the the buffer is initialised only the fields that are needed for the emitter will be used.
typedef struct tfx_particle_soa_s {
	tfxU32 *uid;
	tfxU32 *sprite_index;
	float *age;
	float *inv_max_age;
	float *life;						//age * inv_max_age, stored once by the age pass so the other control passes load 4 bytes instead of the age/inv_max_age pair. NOT clamped to 1. Path-life emitters ignore it and derive life from path_position.
	float *position_x;
	float *position_y;
	float *position_z;
	float *velocity_x;
	float *velocity_y;
	float *velocity_z;
	union {
		tfxU32 *rotation_offsets;		//Packed into 10bit ints for each axis
		float *rotation_offset;			//Just use a float if the particle always faces the camera
	};
	tfxU32 *velocity_normal;			//Packed into 10bit ints
	tfxU64 *quaternion;					//Used for paths where the path can be rotated per particle based on the emission direction
	tfxU32 *depth_index;
	float *path_position;
	float *path_offset;
	tfxU32 *spawn_location;				//Particles of a user spawn locations effect: the slot and generation of the location they spawned at
	tfxU32 *flags_single_loop_count;	//Packed flags and single loop count
	union {
		float *base_velocity;
		float *path_scale_variation;
	};
	float *base_weight;
	float *base_size_x;
	float *base_size_y;
	float *noise_offset_x;				//Per particle translation of the noise field sample position. One
	float *noise_offset_y;				//independent draw per axis - a single scalar shared by all three
	float *noise_offset_z;				//axes confines the spread to the (1,1,1) diagonal of the field.
	float *noise_resolution;
	float *base_roll_spin;
	float *base_pitch_spin;
	float *base_yaw_spin;
	float *intensity_factor;
	float *random_color;
	float *image_frame;
} tfx_particle_soa_t;

typedef struct tfx_spawn_points_soa_s {
	float *position_x;
	float *position_y;
	float *position_z;
	float *captured_position_x;
	float *captured_position_y;
	float *captured_position_z;
	float *age;
	float *single_spawn_age;			//0 until the point's single burst, then milliseconds since it
	tfxU32 *single_spawn_amount;		//This update's burst plus decay tail for the point, only written while decaying
} tfx_spawn_points_soa_t;

typedef struct tfx_sprite_transform_s {
	tfx_vec3_t position;							//The position of the sprite, x, y - world, z, w = captured for interpolating
	tfx_vec3_t rotations;							//Rotations of the sprite
	tfx_vec2_t scale;								//Scale
} tfx_sprite_transform_t;

//When exporting effects as sprite data each frame gets frame meta containing information about the frame such as bounding box and sprite count/offset into the buffer
typedef struct tfx_frame_meta_s {
	tfxU32 index_offset;							//All sprite data is contained in a single buffer and this is the offset to the frame's first sprite. The metrics' layer_offsets split it by layer
	tfxU32 total_sprites;							//The total number of instance_data for all layers in the frame
	tfxU32 captured_offset;							//The amount to offset the captured index by
	tfx_vec3_t min_corner;							//Bounding box min corner
	tfx_vec3_t max_corner;							//Bounding box max corner. The bounding box can be used to decide if this frame needs to be drawn
	tfx_vec3_t bb_center_point;						//The center point of the bounding box. For the fastest checking against a viewing frustum, you can combine this with radius
	float radius;									//The radius of the bounding box
} tfx_frame_meta_t;

typedef struct tfx_ribbon_frame_meta_s {
	tfxU32 index_offset;
	tfxU32 captured_offset;
	tfxU32 ribbon_count;
} tfx_ribbon_frame_meta_t;

typedef struct tfx_ribbon_instance_data_s {	//64 bytes, the baked (and recorded) form of an unpacked tfx_ribbon_t
	tfx_vec4_t position;						//xyz position, w = normalised age
	float width;
	tfxU32 start_index;							//Into shared segment data
	tfxU32 flags;								//tfx_ribbon_flag_bits in the low 8 bits, the hue overtime plus effect hue in turns as a half float in the high 16
	tfxU32 captured_index;						//Previous frame ribbon for interpolation (was _padding_pre_quat)
	tfxU64 quaternion;							//16-bit snorm packed rotation
	float scale;								//Per frame overall_scale. The emitter index is derived from additional's property index
	tfxU32 texture_indexes;
	tfxU32 intensity_gradient_map;
	tfxU32 curved_alpha;
	tfxU32 additional;							//lerp_offset (low 16) + property_index (high 16)
	tfxU32 phase_seed;							//Ribbon uid, hash it to drive per ribbon phase offsets
} tfx_ribbon_instance_data_t;

//Animation sprite data that is used on the cpu to bake the data
typedef struct tfx_sprite_data_soa_s {
	tfx_instance_t *billboard_instance;
	tfx_unique_sprite_id_t *uid;
	float *lerp_offset;
}tfx_sprite_data_soa_t;

typedef struct tfx_ribbon_data_soa_s {
	tfx_ribbon_instance_data_t *ribbon_instance;
	tfx_unique_sprite_id_t *uid;
	float *lerp_offset;
}tfx_ribbon_data_soa_t;

typedef struct tfx_sprite_data_metrics_s {
	tfx_str64_t name;
	tfxKey path_hash;
	tfxU32 start_offset;    //Only applies to animation manager
	tfxU32 frames_after_compression;
	tfxU32 real_frames;
	tfxU32 frame_count;
	float animation_length_in_time;
	tfxU32 total_sprites;
	tfxU32 total_memory_for_sprites;
	tfxU64 layer_mask;								//The layers the effect's particles draw on
	tfxU32 layer_count;
#ifdef __cplusplus
	tfx_vector_t<tfx_frame_meta_t> frame_meta;
	tfx_vector_t<tfx_ribbon_frame_meta_t> ribbon_frame_meta;
	tfx_vector_t<tfxU32> layer_offsets;			//layer_count + 1 per frame: where each of the effect's layers starts in the frame, then where the frame ends
#else
	tfx_vector_t frame_meta;
	tfx_vector_t ribbon_frame_meta;
	tfx_vector_t layer_offsets;
#endif
	tfxAnimationManagerFlags flags;
	tfxAnimationFlags animation_flags;
	//Ribbon Specific metrics
	tfxU32 total_ribbons;
	tfxU32 total_memory_for_ribbons;
	tfxU32 ribbon_start_offset;
	tfxU32 ribbon_segment_start_offset;
#ifdef __cplusplus
	tfx_vector_t<tfxU32> per_property_ribbon_counts;
#else
	tfx_vector_t per_property_ribbon_counts;
#endif
	tfxU32 ribbon_property_start;
	tfxU32 ribbon_property_count;
} tfx_sprite_data_metrics_t;

#ifdef __cplusplus
//Where a layer's sprites start in a frame of baked sprite data. A layer the effect doesn't use gives an empty range at the next layer's start
inline tfxU32 tfx__frame_layer_start(const tfx_sprite_data_metrics_t *metrics, tfxU32 frame, tfxU32 layer) {
	return metrics->layer_offsets[frame * (metrics->layer_count + 1) + tfx__count_bits64(metrics->layer_mask & ((1ull << layer) - 1))];
}

inline tfxU32 tfx__frame_layer_end(const tfx_sprite_data_metrics_t *metrics, tfxU32 frame, tfxU32 layer) {
	const tfxU32 offset_index = frame * (metrics->layer_count + 1) + tfx__count_bits64(metrics->layer_mask & ((1ull << layer) - 1));
	return metrics->layer_offsets[offset_index + ((metrics->layer_mask >> layer) & 1)];
}

//The same by slot, the layer's rank in layer_mask
inline tfxU32 tfx__frame_slot_start(const tfx_sprite_data_metrics_t *metrics, tfxU32 frame, tfxU32 slot) {
	return metrics->layer_offsets[frame * (metrics->layer_count + 1) + slot];
}

inline tfxU32 tfx__frame_slot_end(const tfx_sprite_data_metrics_t *metrics, tfxU32 frame, tfxU32 slot) {
	return metrics->layer_offsets[frame * (metrics->layer_count + 1) + slot + 1];
}
#endif

typedef struct tfx_ribbon_segment_s {
	tfx_vec3_t position;
	tfxU32 frame;			//The path's rotation minimising frame normal, octahedral packed as two snorm16s. Never 0, which is sprite data saved before frames
} tfx_ribbon_segment_t;
tfx__static_assert(sizeof(tfx_ribbon_segment_t) == 16);


typedef struct tfx_sprite_data_s {
	float frame_compression;
	tfx_sprite_data_metrics_t normal;
	tfx_sprite_data_metrics_t compressed;
	tfx_soa_buffer_t real_time_sprites_buffer;
	tfx_sprite_data_soa_t real_time_sprites;
	tfx_soa_buffer_t compressed_sprites_buffer;
	tfx_sprite_data_soa_t compressed_sprites;
	//Ribbon specific data
	tfx_soa_buffer_t real_time_ribbons_buffer;
	tfx_ribbon_data_soa_t real_time_ribbons;
	tfx_soa_buffer_t compressed_ribbons_buffer;
	tfx_ribbon_data_soa_t compressed_ribbons;
#ifdef __cplusplus
	tfx_vector_t<tfx_ribbon_segment_t> shared_segments;
	//Indexed by library ribbon property index. The morph block is shared by every ribbon an emitter spawns, so
	//unlike start_index it has nowhere to live on the 64 byte ribbon record.
	tfx_vector_t<tfxU32> morph_segment_indexes;
#else
	tfx_vector_t shared_segments;
	tfx_vector_t morph_segment_indexes;
#endif
	tfxU32 total_ribbons;
	bool has_ribbons;
} tfx_sprite_data_t;


//One location's share of an emitter's spawn this update. Particles of a run are contiguous in the bank
typedef struct tfx_user_spawn_run_s {
	tfxU32 slot;
	tfxU32 count;
	float weight;							//The location's spawn amount, what the emitter's amount is shared out by
	tfxU32 spawn_ordinal;					//Spawns the location made for this emitter before this run, only set when the emitter steps its angles
	tfx_vec3_t offset;						//The emitter's user_spawn_offset turned by the location, added to the anchor of non relative spawns
	float lod_size;							//The emitter's LoD size at the location, 1 when the effect doesn't use LoD
} tfx_user_spawn_run_t;

typedef struct tfx_ribbon_bucket_s {
	tfx_ribbon_bucket_globals_t globals;
	tfx_ribbon_buffer_info_t buffer_info;
	tfxU32 active_ribbons;
	tfxU32 highest_ribbon_index;
	tfxU32 lowest_ribbon_index;
	tfxU32 highest_segment_index;
	tfxU32 lowest_segment_index;
	tfx_soa_buffer_t ribbons_buffer;
	tfx_ribbon_soa_t ribbons;
#ifdef __cplusplus
	tfx_vector_t<tfx_ribbon_segment_t> segments;
	tfx_vector_t<tfxU32> free_ribbons;
	tfx_vector_t<tfxU32> ribbon_emitter_indexes[2];
	tfx_vector_t<tfxU32> control_ribbon_queue;
	//One thread walks a bucket, so the runs of its user spawn emitters live here rather than in the shared
	//pm->user_spawn_runs that the particle side fills from the single threaded emitter update
	tfx_vector_t<tfx_user_spawn_run_t> user_spawn_runs;
	tfx_storage_map_t<tfxU32> cached_static_path_segments;
	tfx_vector_t<tfxU32> free_lag_blocks[tfxRIBBON_LAG_RING_SIZE_CLASSES];		//Header rows of released lag rings, by ring size
#else
	tfx_vector_t segments;
	tfx_vector_t free_ribbons;
	tfx_vector_t ribbon_emitter_indexes[2];
	tfx_vector_t control_ribbon_queue;
	tfx_vector_t user_spawn_runs;
	tfx_storage_map_t cached_static_path_segments;
	tfx_vector_t free_lag_blocks[tfxRIBBON_LAG_RING_SIZE_CLASSES];
#endif
	tfxRibbonBucketFlags flags;
	tfxU32 sort_key;
	tfxU32 layer;
	//Ribbon uids are [uid_prefix | spawned_ribbons], the bucket's creation order in the top 8 bits, so buckets updating in parallel hand out stage unique ids deterministically
	tfxU32 uid_prefix;
	tfxU32 spawned_ribbons;
} tfx_ribbon_bucket_t;

#ifdef __cplusplus
typedef struct tfx_gpu_shapes_s {
	tfxU32 magic;
	tfx_vector_t<tfx_gpu_image_data_t> list;
}tfx_gpu_shapes_t;
#else
typedef struct tfx_gpu_shapes_s tfx_gpu_shapes_t;
#endif

//An emitter's spawn values sampled once per batch, shared by the CPU spawn stages and the GPU spawn generator
typedef struct tfx_spawn_range_s {
	float base;
	float variation;
} tfx_spawn_range_t;

typedef struct tfx_spawn_size_s {
	tfx_vec2_t base;
	tfx_vec2_t variation;
} tfx_spawn_size_t;

typedef struct tfx_spawn_spin_s {
	float roll;
	float pitch;
	float yaw;
	float roll_variation;
	float pitch_variation;
	float yaw_variation;
} tfx_spawn_spin_t;

typedef struct tfx_spawn_noise_s {
	tfx_vec3_t step_offset;					//Derived from the emitter age so looped emitters repeat the same offsets
	float shared_offset;					//The effect's noise base offset, kept apart from step_offset so the sum is added in the same order
	float offset_variation;
	float resolution;
} tfx_spawn_noise_t;

typedef struct tfx_spawn_emission_s {
	float splatter;
	float pitch;
	float yaw;
	float range;
} tfx_spawn_emission_t;

typedef struct tfx_spawn_work_entry_s {
	tfx_random_t random;
	tfx_stage pm;
	tfx_particle_emitter_properties_t *properties;
	tfx_shared_properties_t *shared_properties;
	tfx_parent_spawn_controls_t *parent_spawn_controls;
	tfxU32 emitter_index;
	tfxU32 parent_index;
	tfx_emission_type emission_type;
	tfxParticleEmitterFlags parent_property_flags;
	tfxEffectPropertyFlags root_effect_flags;
	tfx_particle_soa_t *particle_data;
	struct tfx_user_spawn_locations_s *user_spawn_locations;	//Set when this emitter spawns at the locations given by the user
	tfxU32 user_spawn_run_start;			//Into tfx_stage_t::user_spawn_runs
	tfxU32 user_spawn_cursor;				//The run tfx__spawn_anchor is up to, only ever moves forwards
	tfxU32 user_spawn_run_end;				//The particle index the cursor's run ends at
	tfx_quaternion_t user_spawn_rotation;	//The cursor run's location rotation combined with the emitter's, rebuilt when the cursor moves
	tfx_vec3_t user_spawn_shape_scale;		//The cursor run's emitter width, height and depth multipliers, rebuilt when the cursor moves
	tfxU32 user_spawn_run_count;
	tfxU32 spawn_points_ready;
#ifdef __cplusplus
	tfx_vector_t<tfx_depth_index_t> *depth_indexes;
#else
	tfx_vector_t *depth_indexes;
#endif
	double qty_step_size;
	double tween;
	tfxU32 depth_index_start;
	tfxU32 seed;
	tfxU32 max_spawn_count;
	tfxU32 amount_to_spawn;
	tfxU32 spawn_start_index;
	tfxU32 next_buffer;
	float overall_scale;
	float emitter_age;					//Captured at dispatch because tfx__update_emitter advances emitter.age while the spawn may still be queued
	//Running hash input for this frame's batch of particle uids, seeded in tfx__update_emitter and
	//consumed one particle at a time by tfx__spawn_particle_age.
	tfxU32 particle_uid;
	tfxU32 spawn_ordinal;				//Particles the emitter spawned before this batch, drives the stepped angle distributions
	tfxU32 gpu_ring_free;				//Room left in the emitter's GPU ring, tfxINVALID when it doesn't have one
	tfxU32 grid_start;					//Where a generated grid spawn's march starts this batch
}tfx_spawn_work_entry_t;

//Sampled once per spawn batch so each ribbon only has to pick a point
typedef struct tfx_ribbon_spawn_shape_s {
	tfx_emission_type emission_type;
	tfx_vec3_t emitter_size;
	tfx_vec3_t half_emitter_size;
	float arc_size;
	float arc_offset;
	float dome_cosine_upper;
	float dome_cosine_lower;
	bool fill_area;
}tfx_ribbon_spawn_shape_t;

typedef struct tfx_ribbon_work_entry_s {
	tfx_random_t random;
	tfx_stage pm;
	tfx_ribbon_bucket_t *ribbon_bucket;
	tfx_ribbon_emitter_properties_t *properties;
	tfx_shared_properties_t *shared_properties;
	tfxU32 parent_index;
	tfxRibbonEmitterFlags property_flags;
	tfxEffectPropertyFlags effect_flags;
	tfx_parent_spawn_controls_t *parent_spawn_controls;
	tfx_graph_list_t *graphs;
	tfxU32 new_ribbons;
	tfxU32 amount_to_spawn;
	double tween;
	double qty_step_size;
	float overall_scale;
	struct tfx_user_spawn_locations_s *user_spawn_locations;	//Set when this ribbon emitter spawns at the locations given by the user
	tfxU32 user_spawn_run_start;
	tfxU32 user_spawn_run_count;
}tfx_ribbon_work_entry_t;

typedef struct tfx_control_work_entry_s {
	float node_count;
	tfxU32 start_index;
	tfxU32 end_index;
	tfxU32 wide_end_index;
	tfxU32 start_diff;
	tfxU32 running_sprite_offset;
	tfxU32 sprites_index;
	tfxU32 instance_offset;
	tfxU32 sprite_buffer_end_index;
	tfxU32 emitter_index;
	tfx_stage pm;
	tfx_graph_list_t *graphs;
	tfxU32 layer;
	tfx_particle_emitter_properties_t *properties;
	tfx_shared_properties_t *shared_properties;
	tfx_buffer_t *sprite_instances;
#ifdef __cplusplus
	tfx_vector_t<tfx_depth_index_t> *depth_indexes;
#else
	tfx_vector_t *depth_indexes;
#endif
	tfx_emitter_path_t *path;
	bool sample_path_life;
	float overall_scale;
	float global_stretch;
	float global_intensity;
	float global_noise;
	float effect_hue;					//Turns, 0 for an emitter excluded from global hue
	//Resolved once per emitter per frame by tfx_setup_forces_policy. Lives here rather than in the policy
	//context so the context stays small enough to keep living in registers across the chain, which is the
	//cost the force list was always most likely to pay. Only the entries that can contribute are written,
	//so resolved_force_count is not properties->force_count.
	tfx_force_resolved_t resolved_forces[tfxMAX_FORCES];
	tfxU32 resolved_force_count;
	//Where each type's run sits inside resolved_forces. Grouping them at setup is what keeps the type switch out
	//of the particle loop: each group is walked by its own monomorphic loop, and a type nobody authored is an
	//empty range.
	tfxU32 force_group_start[tfxFORCE_TYPE_COUNT];
	tfxU32 force_group_count[tfxFORCE_TYPE_COUNT];
	//Where each group's per location run (Effect/Emitter space at user spawn locations) starts, after its world run. On a local bank only the location timed ones have one
	tfxU32 force_location_start[tfxFORCE_TYPE_COUNT];
	struct tfx_user_spawn_locations_s *force_locations;
	//The host's effect position that every location stands in for
	tfx_vec3_t force_location_anchor;
	//A relative, trajectory or edge traversal bank is in its location's frame already
	bool force_locations_in_place;
	//The emitter's spawn delay and loop length, which turn a location's age into the time its timed forces run on
	float location_delay;
	float location_loop_length;
	float location_inverse_loop_length;
}tfx_control_work_entry_t;

typedef struct tfx_stage_work_entry_s {
	tfx_stage pm;
	double elapsed_time;
	tfxU32 step_count;
	tfxU32 write_step_count;		//How many of the last steps write instances
} tfx_stage_work_entry_t;

typedef struct tfx_control_ribbon_work_entry_s {
	tfxU32 ribbon_index;
	tfx_stage pm;
	tfx_random_t random;
	tfx_ribbon_bucket_t *ribbon_bucket;
	tfxU32 ribbon_count;
} tfx_control_ribbon_work_entry_t;

typedef struct tfx_particle_age_work_entry_s {
	tfxU32 start_index;
	tfxU32 emitter_index;
	tfxU32 wide_end_index;
	tfxU32 start_diff;
	tfx_particle_emitter_properties_t *properties;
	tfx_shared_properties_t *shared_properties;
	tfx_stage pm;
}tfx_particle_age_work_entry_t;

typedef struct tfx_sort_work_entry_s {
#ifdef __cplusplus
	tfx_bucket_array_t<tfx_particle_soa_t> *bank;
	tfx_vector_t<tfx_depth_index_t> *depth_indexes;
#else
	tfx_bucket_array_t *bank;
	tfx_vector_t *depth_indexes;
#endif
} tfx_sort_work_entry_t;


typedef struct tfx_animation_instance_ribbon_data_s {
	tfxU32 ribbon_count;                //The number of ribbons to be drawn per emitter
	tfxU32 offset_into_ribbon_data;     //The starting ofset in the buffer that contains all the ribbon data
} tfx_animation_instance_ribbon_data_t;

//An anim instance is used to let the gpu know where to draw an animation with sprite data. 64 bytes
typedef struct tfx_animation_instance_s {
	tfx_vec3_t position;                //position that the instance should be played at
	float scale;                        //Scales the overal size of the animation
	tfxU32 sprite_count;                //The number of instance_data to be drawn
	tfxU32 ribbon_count;                //The number of ribbons to be drawn
	tfxU32 frame_count;                 //The number of frames in the animation
	tfxU32 offset_into_sprite_data;     //The starting ofset in the buffer that contains all the sprite data
	tfxU32 offset_into_ribbon_data;     //The starting ofset in the buffer that contains all the ribbon data
	tfxU32 info_index;                  //Index into the effect_animation_info storage map to get at the frame meta
	float current_time;                 //Current point of time in the animation
	float animation_length_in_time;     //Total time that the animation lasts for
	float tween;                        //The point time within the frame (0..1)
	tfxAnimationInstanceFlags flags;    //Flags associated with the instance
	tfxU32 frame;                       //The frame meta the last update or cycle picked, which holds the instance's per layer ranges
	tfxU32 padding1;
} tfx_animation_instance_t;

typedef struct tfx_animation_ribbon_properties_s {
	tfxU32 segment_count;
	tfxU32 sample_count;			//Path samples stored per ribbon, segment_count * samples_per_segment
	tfxU32 tessellation;
	tfxRibbonBucketComputeShaderType shader_type;	//[lighting << 8 | angle type], as tfx_gpu_ribbon_emitter_t's angle_type
	tfxU32 color_ramp_index;
	tfxU32 segment_data_offset;
	float animation_frames;
	tfxU32 start_frame_index;
	tfxU32 flags;
	tfxU32 graph_lookup_offset;		//Into the animation manager's ribbon_graph_data, not the library's global table
	tfxU32 bucket_index;
	tfxU32 morph_segment_start_index;	//Absolute index into the animation manager segment array, tfxINVALID when the emitter does not morph
	float noise_frequency;
	float noise_speed;
	float noise_phase_range;
	float noise_lock_rate;
	tfxU32 noise_packed;
	tfxU32 layer;
	float alpha_threshold;
} tfx_animation_ribbon_properties_t;

//tfx_animation_ribbon_properties in timelinefx.slang has to agree with this byte for byte
tfx__static_assert(sizeof(tfx_animation_ribbon_properties_t) == 76);
//Sprite data before file version 8 saved the entries without the layer and alpha threshold
tfx__static_assert(offsetof(tfx_animation_ribbon_properties_t, layer) == 68);

typedef struct tfx_animation_ribbon_bucket_s {
	tfxKey bucket_id;
	tfxU32 segment_count;
	tfxU32 tessellation;
	tfxU32 layer;
	tfxU32 max_ribbon_count;
	//Per-frame dynamic (set during Update/Cycle):
	tfxU32 ribbon_count;
	tfxU32 ribbon_offset;
	tfxU32 index_offset;
	tfxU32 vertex_offset;
	tfx_ribbon_bucket_globals_t globals;	//Filled by tfx_NextAnimationRibbonDispatch
} tfx_animation_ribbon_bucket_t;

typedef struct tfx_color_ramp_bitmap_data_t {
#ifdef __cplusplus
	tfx_storage_map_t<tfxU32> color_ramp_ids;
	tfx_vector_t<tfx_bitmap_t> color_ramp_bitmaps;
#else
	tfx_storage_map_t color_ramp_ids;
	tfx_vector_t color_ramp_bitmaps;
#endif
	tfxU32 color_ramp_count;
}tfx_color_ramp_bitmap_data_t;

#ifdef __cplusplus
//Use the animation manager to control playing of pre-recorded effects
typedef struct tfx_animation_manager_s {
	tfxU32 magic;
	//All of the sprite data for all the animations that you might want to play on the GPU.
	//This could be deleted once it's uploaded to the GPU
	tfx_vector_t<tfx_instance_t> sprite_data;
	//List of active instances that are currently playing
	tfx_vector_t<tfx_animation_instance_t> instances;
	//List of instances in use. These index into the instances list above
	tfx_vector_t<tfxU32> instances_in_use[2];
	//List of free instance indexes
	tfx_vector_t<tfxU32> free_instances;
	//List of indexes into the instances list that will actually be sent to the GPU next frame
	//Any instances deemed not in view can be culled for example by not adding them to the queue
	tfx_vector_t<tfx_animation_instance_t> render_queue;
	//The compute shader needs to know when to switch from one animation instance to another as it
	//progresses through all the instance_data that need to be rendered. So this array of offsets tells
	//it when to do this. So 0 will always be in the first slot, then the second element will be 
	//the total number of instance_data to be drawn for the first animation instance and so on. When the
	//global index is more than or equal to the next element then we start on the next animation
	//instance and draw those instance_data.
	tfx_vector_t<tfxU32> offsets;
	//We also need to upload some emitter/ribbon properties to the GPU as well such as the sprite handle.
	//These can be looked up byt the sprite in the compute shader and the values applied to the sprite
	//before going to the vertex shader
	tfx_vector_t<tfx_gpu_particle_properties_t> emitter_properties;
	//Each animation has sprite data settings that contains properties about each animation
	tfx_vector_t<tfx_sprite_data_settings_t> sprite_data_settings;
	//Every animation that gets added to the animation manager gets info added here that describes
	//where to find the relevent sprite data in the buffer and contains other frame meta about the 
	//animation
	tfx_storage_map_t<tfx_sprite_data_metrics_t> effect_animation_info;
	//When loading in a tfxsd file the shapes are put here and can then be used to upload to the GPU
	//Other wise if you're adding sprite data from an effect library then the shapes will just be
	//referenced from there instead
	tfx_storage_map_t<tfx_image_data_t> particle_shapes;
	//Flips between 1 and 0 each frame to be used when accessing instances_in_use
	tfxU32 current_in_use_buffer;
	//This struct contains the size of the buffers that need to be uploaded to the GPU. Offsets and 
	//animation instances need to be uploaded every frame, but the sprite data only once before you
	//start drawing anything
	tfx_animation_buffer_metrics_t buffer_metrics;
	//Storage for the color ramps for all the effect sprite data in the animation manager
	tfx_color_ramp_bitmap_data_t color_ramps;
	//Bit flag field
	tfxAnimationManagerFlags flags;
	//The update frequency that the animations are recorded at. 60 is the recommended default
	float update_frequency;
	//Any pointer to user data that you want to use in callbacks such
	void *user_data;
	//Callback which you can assign in order to decide if an animation instance should be added to the render queue
	//the next frame. This callback is called inside the tfx_UpdateAnimationManager function. Set the callback
	//with SetAnimationManagerCallback
	tfx_maybe_render_instance_callback maybe_render_instance_callback;

	//Ribbon management
	tfx_vector_t<tfxU32> ribbon_offsets;
	tfx_vector_t<tfx_ribbon_instance_data_t> ribbon_data;
	tfx_vector_t<tfx_ribbon_segment_t> ribbon_segment_data;
	tfx_vector_t<tfx_animation_ribbon_properties_t> ribbon_properties;
	tfx_vector_t<tfx_animation_instance_ribbon_data_t> ribbon_property_metrics;
	tfx_vector_t<tfx_gpu_graph_data_t> ribbon_graph_data;		//Each ribbon emitter's graph lookups, copied when its sprite data is added so playback needs no library
	tfx_vector_t<tfx_animation_ribbon_bucket_t> animation_ribbon_buckets;
} tfx_animation_manager_t;
#endif

typedef struct tfx_effect_index_s {
	tfxEffectID index;
	float depth;
	tfxU32 sort_key;			//Copied from the effect before sorting so the order the frame was laid out in can be read back with it
}tfx_effect_index_t;

typedef struct tfx_warmup_entry_s {
	tfxEffectID effect_index;
	float millisecs;
} tfx_warmup_entry_t;

typedef enum {
	tfxUserSpawnLocationFlags_active = 1 << 0,
	tfxUserSpawnLocationFlags_transient = 1 << 1,		//Removed automatically after the update it was added in
	tfxUserSpawnLocationFlags_paused = 1 << 2,			//Still exists and is still followed, but spawns nothing and stops ageing
	tfxUserSpawnLocationFlags_has_factors = 1 << 3,		//A multiplier isn't at its default
	tfxUserSpawnLocationFlags_counting_down = 1 << 4,	//expire_countdown is running, the slot frees when it reaches zero
	tfxUserSpawnLocationFlags_expiring = 1 << 5,		//Soft expired: counting down AND not spawning, so looping singles stop looping
	tfxUserSpawnLocationFlags_has_shape_scale = 1 << 6,	//An emitter width, height or depth multiplier isn't 1
	tfxUserSpawnLocationFlags_fresh = 1 << 7,			//Added or restarted, so its first tick sees age 0 and fires single shots at delay 0
} tfx_user_spawn_location_flag_bits;

typedef enum {
	tfxUserSpawnLocationRequestFlags_added = 1 << 0,			//Waiting for the apply step to start it
	tfxUserSpawnLocationRequestFlags_transient = 1 << 1,
	tfxUserSpawnLocationRequestFlags_no_auto_remove = 1 << 2,
	tfxUserSpawnLocationRequestFlags_teleport = 1 << 3,			//Cleared once applied
	tfxUserSpawnLocationRequestFlags_tweaks_changed = 1 << 4,	//Cleared once applied
	tfxUserSpawnLocationRequestFlags_paused = 1 << 5,
	tfxUserSpawnLocationRequestFlags_expiring = 1 << 6,			//Never cleared, a soft expire can't be taken back
	tfxUserSpawnLocationRequestFlags_expire_effect = 1 << 7,
} tfx_user_spawn_location_request_flag_bits;

typedef enum {
	tfxUserSpawnLocationListFlags_has_rotation = 1 << 0,		//Rebuilt each update so an emitter can skip the tweak work entirely when nobody has set any
	tfxUserSpawnLocationListFlags_has_factors = 1 << 1,
	tfxUserSpawnLocationListFlags_restart_pending = 1 << 2,	//The effect restarted in place, the next apply step starts every location over as if it was just added
	tfxUserSpawnLocationListFlags_has_shape_scale = 1 << 3,
	tfxUserSpawnLocationListFlags_expire_when_empty = 1 << 4,	//A location was added with tfxSpawnLocationAdd_expire_effect, so the effect soft expires when the list empties
	tfxUserSpawnLocationListFlags_has_had_location = 1 << 5,	//So diagnostics can tell an effect that played out from one that never started
} tfx_user_spawn_location_list_flag_bits;

//Ordered so everything the per particle gather reads comes first: position and captured_position for the transform, flags and generation
//for the liveness check and packed_rotation for the relative rotation. age is only gathered per particle by a location timed force
typedef struct tfx_user_spawn_location_s {
	tfx_vec3_t position;
	tfx_vec3_t captured_position;
	tfxUserSpawnLocationFlags flags;
	tfxU32 generation;								//The slot generation when it was added, stale once the user removes it
	tfxU64 packed_rotation;							//16 bit snorm quaternion, identity until the user sets one
	double age;
	double previous_age;							//Before the last tick, -1 until the location has been through one
} tfx_user_spawn_location_t;

typedef struct tfx_user_spawn_multipliers_s {
	float particle_width;
	float particle_height;
	float velocity;
	float life;
	float spin;
	float intensity;
	float splatter;
	float weight;
	float noise_offset;								//Added rather than multiplied, 0 by default
	float emitter_width;							//The size of the shape the emitter spawns in, like the effect's emitter width, height and depth
	float emitter_height;
	float emitter_depth;
} tfx_user_spawn_multipliers_t;

//Per location values that the per particle gather never touches, kept in their own list indexed by the same slot so they don't widen
//tfx_user_spawn_location_t. Only the spawn passes and the apply step read these, both of which walk locations sequentially
typedef struct tfx_user_spawn_tweaks_s {
	tfx_user_spawn_multipliers_t multipliers;
	float largest_life_multiplier;					//At least 1, the longest anything spawned here can live relative to the effect, which countdowns must cover
	float expire_countdown;							//Milliseconds left before a soft expiring location frees its slot
	tfxU32 user_data;								//tfx_SetSpawnLocationUserData
} tfx_user_spawn_tweaks_t;

//What the host last asked for at a slot, written straight by the tfx_*SpawnLocation api and copied into the live location by the
//apply step, which walks these alongside the locations every update
typedef struct tfx_user_spawn_location_request_s {
	tfx_vec3_t position;
	tfxU32 generation;								//Bumped when the slot is freed, which is what makes old ids stale
	tfxUserSpawnLocationRequestFlags flags;
} tfx_user_spawn_location_request_t;

//Only read when tfxUserSpawnLocationRequestFlags_tweaks_changed or a new soft expire says so, kept apart to keep the requests narrow
typedef struct tfx_user_spawn_requested_tweaks_s {
	tfxU64 packed_rotation;
	tfx_user_spawn_multipliers_t multipliers;
	float expire_time;								//0 means work it out from the effect's longest lived emitter when it's applied
	tfxU32 user_data;
} tfx_user_spawn_requested_tweaks_t;

#ifdef __cplusplus
//The spawn locations a user has given to one effect. locations, tweaks and active_slots are only changed in tfx_UpdateStage
//while no update is running, the update only reads them. The rest belong to the thread calling the tfx_*SpawnLocation api.
typedef struct tfx_user_spawn_locations_s {
	tfx_vector_t<tfx_user_spawn_location_t> locations;		//Indexed by slot, so a slot never moves while it's in use
	tfx_vector_t<tfx_user_spawn_tweaks_t> tweaks;			//Parallel to locations, same slot indexing
	tfx_vector_t<float> lod_positions;						//Parallel to locations, each one's LoD position this tick when the effect uses LoD
	tfx_vector_t<tfxU32> active_slots;
	tfx_vector_t<tfx_user_spawn_location_request_t> requests;			//Indexed by slot, sized by every slot ever handed out
	tfx_vector_t<tfx_user_spawn_requested_tweaks_t> requested_tweaks;	//Parallel to requests
	tfx_vector_t<tfxU32> added_slots;						//Added since the last apply step, may hold a slot more than once
	tfx_vector_t<tfxU32> free_slots;
	tfxU32 effect_slot;
	//How long the effect runs for at one location, 0 if it never ends. Cached per effect because working it out sweeps every
	//emitter's spawn window and a host can add locations every frame
	float auto_remove_time;
	tfxUserSpawnLocationListFlags flags;
	//Where this list's table went in the GPU frame, valid while gpu_frame_fetch matches the stage's gpu_fetch_count
	tfxU32 gpu_frame_offset;
	tfxU32 gpu_frame_fetch;
} tfx_user_spawn_locations_t;
#endif

typedef struct tfx_free_particle_bank_s {
	tfxU32 index;
	double freed_time;					//The stage's tick_time when the bank went idle
} tfx_free_particle_bank_t;

//Use the effect manager to add multiple effects to your scene
#ifdef __cplusplus
typedef struct tfx_stage_s {
	tfxU32 magic;
	tfx_vector_t<tfx_soa_buffer_t> particle_array_buffers;
	tfx_bucket_array_t<tfx_particle_soa_t> particle_arrays;
	tfx_vector_t<tfx_soa_buffer_t> particle_location_buffers;
	tfx_bucket_array_t<tfx_spawn_points_soa_t> particle_location_arrays;
	//Idle banks per emitter path hash, oldest first because they're taken from the back
	tfx_storage_map_t<tfx_vector_t<tfx_free_particle_bank_t>> free_particle_lists;
	tfx_storage_map_t<tfx_vector_t<tfx_free_particle_bank_t>> free_particle_location_lists;
	//Bank slots whose memory was freed, reused before a new slot is added
	tfx_vector_t<tfxU32> empty_particle_banks;
	tfx_vector_t<tfxU32> empty_particle_location_banks;
	tfx_storage_map_t<tfx_vector_t<tfxU32>> free_ribbon_segment_lists;
	tfx_storage_map_t<tfx_ribbon_bucket_t> ribbon_segment_buckets;
	//GPU particle simulation, only used when info.gpu_particle_capacity is set
	tfx_vector_t<tfx_gpu_particle_group_t> gpu_groups;		//One per run_on_gpu emitter instance, indexed by state_properties.gpu_group_index
	tfx_vector_t<tfxU32> free_gpu_groups;
	tfx_vector_t<tfx_gpu_group_order_t> gpu_group_order;	//Live groups by layer, then sort key, then index
	tfx_vector_t<tfx_gpu_key_range_t> gpu_key_ranges;		//By layer then sort key
	tfxU32 gpu_layer_key_ranges[tfxLAYERS + 1];				//Each layer's first entry in gpu_key_ranges
	tfxU32 gpu_key_range_position;							//tfx_GetNextInstanceKeyRange's place in the layer's GPU key ranges
	tfx_allocator *gpu_pool_allocator;						//Hands out ring ranges of the pool, offsets are in particles
	void *gpu_pool_blocks;									//Proxy block headers for gpu_pool_allocator
	tfx_vector_t<tfx_gpu_pack_work_entry_t> gpu_pack_work;
	//Everything since the last tfx_GetGPUParticleFrame, cleared by the first tick after it
	tfx_vector_t<tfx_gpu_particle_spawn_t> gpu_spawns;
	tfx_vector_t<tfx_gpu_particle_force_t> gpu_force_rows;	//Every recorded tick's forces and generated spawn blocks, a tick's force_offset and generated upload_offset index it until the fetch rebases them
	tfx_vector_t<tfx_gpu_particle_dispatch_t> gpu_frame_dispatches;
	tfx_vector_t<tfx_gpu_particle_tick_t> gpu_frame_ticks;
	tfx_vector_t<tfx_gpu_spawn_location_t> gpu_frame_locations;
	tfxU32 gpu_fetch_count;
	tfxU32 gpu_instance_start;
	tfxU32 gpu_instance_count;
	tfxU32 gpu_layer_start[tfxLAYERS];
	tfxU32 gpu_layer_count[tfxLAYERS];
	tfxU64 gpu_dropped_spawns;
	tfxU32 unfetched_gpu_updates;			//Updates that recorded GPU ticks since the last tfx_GetGPUParticleFrame
	//tfx_emitter_tip_bits already shown, by emitter path hash. Kept under TFX_DISABLE_TIPS so the layout doesn't depend on it
	tfx_storage_map_t<tfxU32> tips_shown;

	//Only used when using distance from camera ordering. New particles are put in this list and then merge sorted into the particles buffer
	tfx_vector_t<tfx_sort_work_entry_t> sorting_work_entry;
	tfx_vector_t<tfx_spawn_work_entry_t> spawn_work;
	tfx_stage_work_entry_t manager_work;
	tfx_vector_t<tfx_ribbon_work_entry_t> ribbon_work;
	tfx_vector_t<tfx_control_work_entry_t> control_work;
	tfx_vector_t<tfx_control_ribbon_work_entry_t> ribbon_control_work;
	tfx_vector_t<tfx_particle_age_work_entry_t> age_work;
	tfx_vector_t<tfx_warmup_entry_t> warmup_effects[2];
	tfx_vector_t<tfxParticleID> particle_indexes;
	tfx_vector_t<tfxU32> free_particle_indexes;
	tfx_vector_t<tfx_effect_index_t> effects_in_use[2];
	tfx_vector_t<tfxU32> control_emitter_queue;
	tfx_vector_t<tfx_effect_index_t> free_effects;
	//Per effect slot, bumped whenever the slot is freed so effect ids from its previous use go stale
	tfx_vector_t<tfxU32> effect_generations;
	tfx_vector_t<tfxU32> free_emitters;
	tfx_vector_t<tfxU32> free_gpu_ribbon_emitters;
	tfx_vector_t<tfxU32> free_ribbon_emitters;
	tfx_vector_t<tfx_effect_state_t> effects;
	tfx_vector_t<tfx_particle_emitter_state_t> emitters;
	tfx_vector_t<tfx_gpu_ribbon_emitter_t> gpu_ribbon_emitters;
	tfx_vector_t<tfx_ribbon_emitter_state_t> ribbon_emitters;
	tfx_vector_t<tfx_spawn_work_entry_t *> deffered_spawn_work;
	tfx_vector_t<tfx_ribbon_work_entry_t *> deffered_ribbon_spawn_work;
	tfx_vector_t<tfx_user_spawn_locations_t *> user_spawn_location_lists;
	//Filled while emitters update one at a time and only read by the deferred spawn work after, so it can grow freely
	tfx_vector_t<tfx_user_spawn_run_t> user_spawn_runs;
	tfx_vector_t<tfx_unique_sprite_id_t> unique_sprite_ids[2][tfxLAYERS];
	tfx_spawn_callback spawn_callback;				//tfx_SetStageSpawnCallback, places the particles of User emitters the CPU spawns
	void *spawn_callback_user_data;

	tfx_work_queue_t work_queue;
	//The info config that was used to initialise the effect manager. This can be used to alter and the reconfigure the effect manager
	tfx_stage_info_t info;
	//Banks of instance_data. All emitters write their sprite data to these banks. 
	tfx_buffer_t instance_buffer;
	//The instances written by the update before instance_buffer's, which captured_index points into. Only kept when double buffering sprites
	tfx_buffer_t previous_instance_buffer;
	tfx_buffer_t instance_buffer_for_recording[2][tfxLAYERS];
	tfxU32 current_sprite_buffer;
	//Sub steps left in this update including the current one, so effects can spread the movement since the last update across them
	tfxU32 steps_remaining;
	tfxU32 highest_depth_index;

	//The maximum number of effects that can be updated per frame in the effect manager. If you're running effects with particles that have sub effects then this number might need 
	//to be relatively high depending on your needs. Use Init to udpate the sizes if you need to. Best to call Init at the start with the max numbers that you'll need for your application and don't adjust after.
	tfxU32 max_effects;
	//The current effect buffer in use, can be either 0 or 1
	tfxU32 current_ebuff;
	//For looping through active effects with GetNextEffect function
	tfxU32 effect_index_position;
	tfx_ribbon_buffer_requirements_t ribbon_buffer_requirements;
	tfxU32 current_ribbon_count;
	tfxU32 current_particle_count;


	tfxU32 layer_sizes[tfxLAYERS];
	tfxU32 layer_start[tfxLAYERS];
	//The layer limits' budget. Last update's size is never less than what's still alive on the layer
	tfxU32 previous_layer_sizes[tfxLAYERS];
	tfxU32 layer_spawns[tfxLAYERS];
	tfxU32 fixed_buffer_reserved;				//Without dynamic sprite allocation: the particles in the updating banks plus this update's spawns so far

	//Stage wide totals across every ribbon bucket, reserved atomically by the per bucket spawn threads. Rows and path
	//blocks are never reclaimed before a stage clear, so these only grow and bound what the staging copy can write.
	volatile tfxU32 ribbon_rows_allocated;
	volatile tfxU32 ribbon_spine_segments_allocated;
	volatile tfxU32 ribbon_path_samples_allocated;

	int mt_batch_size;
	//We might not need these now.
	tfx_sync_t add_effect_mutex;
	tfx_sync_t updating;
	tfx_sync_t update_thread_mutex;

#ifdef _WIN32
	void *update_thread;
#else
	pthread_t update_thread;
#endif
	//The update thread is persistent: it is created on the first multithreaded
	//tfx_UpdateStage and lives until tfx_FreeStage, parked on update_thread_mutex's
	//full_condition between frames.
	//All three flags below are written and read ONLY under update_thread_mutex - that is
	//what makes plain bools safe here rather than atomics. Reading one outside the lock is
	//a data race even though it looks harmless.
	bool update_thread_active; 	//  update_thread_active   an update is in flight - the handshake predicate
	bool update_thread_started; //  update_thread_started  the persistent thread exists
	bool update_thread_exit; 	//  update_thread_exit     shutdown requested; the thread breaks out of its loop
	//Stable, unique id for this stage, assigned from a global counter at creation. Used to
	//give each stage's update thread a distinguishable name in a profiler; there is no
	//other source of stage identity (the pointer is unstable across runs).
	tfxU32 stage_index;
	//Thread id of the thread that currently owns a long-running operation on
	//this pm (sprite data recording). Only valid while
	//tfxStageFlags_recording_sprites is set, both written and read
	//under update_thread_mutex.
	tfx_thread_id_t recording_thread_id;

	tfx_random_t random;
	tfx_random_t threaded_random;
	tfx_lookup_mode lookup_mode;
	//For when particles are ordered by distance from camera
	tfx_vec3_t camera_front;
	tfx_vec3_t camera_position;

	tfxU32 unique_particle_id;    //Used when recording sprite data
	//When using single particles, you can flag the emitter to set the max_age of the particle to the 
	//length in time of the animation so that it maps nicely to the animation
	float animation_length_in_time;

	//These can possibly be removed at some point, they're debugging variables
	tfxU32 particle_id;

	tfxStageFlags flags;
	//The length of time that passed since the last time Update() was called
	double frame_length;
	//You can cap the frame length to a maximum amount which I put in mainly for when stepping through 
	//with a debugger and you don't want to advance the particles too much because obviously a lot of
	//time is passing between frames because you're stepping through the code. Default is 240ms.
	float max_frame_length;
	double warmup_delta_time;
	tfxWideFloat frame_length_wide;
	double update_time;
	tfxWideFloat update_time_wide;
	double unwritten_update_time;		//Seconds of ticks since the last one that wrote instances, which the next write's captured positions span
	double tick_time;					//Milliseconds of ticks the stage has run, stamps freed particle arrays for tfx_TrimParticleArrays
	double pending_write_span;			//Milliseconds simulated since the last update that wrote instances, kept on the caller's thread
	double last_write_span;				//Milliseconds between the instances the last write captured and the ones it wrote, for tfx_GetStageInterpolation
	float lod_distance_scale;			//tfx_SetStageLODDistanceScale, 0 turns LoD off

	//Stage global forces: host mutators write requested_*, tfx__apply_global_forces snapshots into active_* at the update join point
	tfx_vec3_t global_wind_medium;
	tfxU32 resolved_global_force_count;
	bool has_global_wind;
	bool requested_global_forces_enabled;
	bool active_global_forces_enabled;
	tfxU32 requested_global_force_count;
	tfxU32 active_global_force_count;
	tfxU32 global_force_group_start[tfxFORCE_TYPE_COUNT];
	tfxU32 global_force_group_count[tfxFORCE_TYPE_COUNT];
	tfxU32 global_force_generations[tfxMAX_GLOBAL_FORCES];
	float global_force_outer_radius_sq[tfxMAX_GLOBAL_FORCES];
	float global_force_inner_radius_sq[tfxMAX_GLOBAL_FORCES];
	tfx_global_force_state_t requested_global_forces[tfxMAX_GLOBAL_FORCES];
	tfx_global_force_state_t active_global_forces[tfxMAX_GLOBAL_FORCES];
	tfx_force_resolved_t resolved_global_forces[tfxMAX_GLOBAL_FORCES];
	tfx_graph_wide_t resolved_global_force_profiles[tfxMAX_GLOBAL_FORCES];
	tfx_resolved_global_force_scalar_t resolved_global_force_scalars[tfxMAX_GLOBAL_FORCES];
} tfx_stage_t;
#endif

typedef struct tfx_effect_library_stats_s {
	tfxU32 total_effects;
	tfxU32 total_particle_emitters;
	tfxU32 total_ribbon_emitters;
	tfxU32 total_node_lookup_indexes;
	tfxU32 total_shapes;
	tfxU64 required_graph_node_memory;
	tfxU64 required_graph_lookup_memory;
	tfxU32 reserved1;
	tfxU32 reserved2;
	tfxU32 reserved3;
	tfxU32 reserved4;
	tfxU32 reserved5;
	tfxU32 reserved6;
	tfxU32 reserved7;
}tfx_effect_library_stats_t;

#ifdef __cplusplus
//Where a shape's image lives in the library's folder or package, and the size of the whole sheet, which the frame size alone can't give
typedef struct tfx_shape_file_s {
	tfx_str256_t file_name;
	tfxU32 sheet_width;
	tfxU32 sheet_height;
} tfx_shape_file_t;

#define tfxSPAWN_MAP_MAX_SIZE 4096
//A Bitmap emitter's spawn grid, keyed in the library by tfx__spawn_map_hash. Only width, height and values are saved,
//the editor bakes the threshold in so any non zero value is a texel that spawns
typedef struct tfx_spawn_map_s {
	tfxU32 width;
	tfxU32 height;
	tfx_vector_t<tfxU8> values;
	//Packed x (12 bits), y (12 bits) and an outward edge angle (8 bits, edge texels only), both in row order
	tfx_vector_t<tfxU32> points;
	tfx_vector_t<tfxU32> edge_points;
	float inverse_width;
	float inverse_height;
	//Share of the grid that spawns, so the spawn ratio follows the visible area rather than the whole rectangle
	float coverage;
} tfx_spawn_map_t;

//A deleted layer is a gap: an empty name, no flags and no limit
typedef struct tfx_layer_settings_s {
	tfx_str32_t name;
	tfxLayerFlags flags;
	tfxU32 max_particles;			//CPU particles the layer can hold across the stage, 0 for no limit beyond the stage's
} tfx_layer_settings_t;

typedef struct tfx_library_s {
	tfxU32 magic;
	tfxErrorFlags error_flags;
	tfx_layer_settings_t layers[tfxLAYERS];
	tfxU32 layer_count;				//Gaps included, at least 2
	//Names this library in the stages' ribbon path caches. Never reused, unlike the address of a freed library.
	//A refresh needs no new one: an updated effect is given new path slots, so its old blocks can't be matched.
	tfxU32 path_cache_id;
	tfx_storage_map_t<tfx_effect_descriptor> effect_paths;
	tfx_vector_t<tfx_effect_descriptor> effects;
	tfx_storage_map_t<tfx_image_data_t> particle_shapes;
	tfx_storage_map_t<tfx_shape_file_t> shape_files;	//Keyed by image hash, like particle_shapes
	tfx_storage_map_t<tfx_spawn_map_t> spawn_maps;		//Keyed by spawn_map_hash, shared by every Bitmap emitter baked from the same grid
	tfx_vector_t<tfx_particle_emitter_properties_t> emitter_properties;
	tfx_vector_t<tfx_shared_properties_t> shared_properties;
	tfx_vector_t<tfx_ribbon_emitter_properties_t> ribbon_properties;
	tfx_vector_t<tfx_gpu_particle_properties_t> particle_gpu_properties;
	tfx_storage_map_t<tfx_sprite_data_t> pre_recorded_effects;

	tfx_bucket_array_t<tfx_emitter_path_t> paths;
	tfx_vector_t<tfx_graph_list_t> graphs;
	tfx_vector_t<tfx_sprite_data_settings_t> sprite_data_settings;
	tfx_vector_t<tfx_preview_camera_settings_t> preview_camera_settings;

	tfx_vector_t<tfxU32> free_graph_lists;
	tfx_vector_t<tfxU32> free_preview_camera_settings;
	tfx_vector_t<tfxU32> free_particle_emitter_properties;
	tfx_vector_t<tfxU32> free_shared_emitter_properties;
	tfx_vector_t<tfxU32> free_ribbon_emitter_properties;
	tfx_vector_t<tfxU32> free_particle_gpu_properties;
	tfx_vector_t<tfxU32> free_paths;
	tfx_vector_t<tfxU32> free_infos;
	tfx_vector_t<tfxU32> free_keyframes;
	tfx_vector_t<tfxU32> free_color_ramp_rows;		//Only ever filled by freed template emitters, which own their rows exclusively

	tfx_gpu_shapes gpu_shapes;
	tfx_color_ramp_bitmap_data_t color_ramps;
	tfxU32 particle_properties_version;		//tfx_GetParticlePropertiesVersion
	tfxU32 color_ramps_version;				//tfx_GetColorRampsVersion
	tfxU32 gpu_shapes_version;
	tfx_vector_t<tfxU32> color_ramp_layer_versions;	//color_ramps_version when each layer was last plotted
	//Placement in the global buffers, set by tfx_UpdateGlobalGPUData
	tfx_vector_t<tfxU32> global_ramp_layers;		//Global slot of each local ramp layer
	tfxU32 global_property_base;
	tfxU32 global_shape_base;
	tfxU32 global_synced_properties_version;
	tfxU32 global_synced_color_ramps_version;
	tfxU32 global_synced_gpu_shapes_version;
	bool global_placed;
	//Get an effect from the library by index
	tfx_str256_t name;
	bool open_library;
	bool dirty;
	tfxU32 version;
	//The tfxFILE_VERSION the library was loaded from, so the editor can report what changed since
	tfxU32 file_version;
	//Every template cloned out of this library.
	tfx_vector_t<tfx_effect_template> effect_templates;
	tfx_stream_t library_file_path;
	tfxU32 uid;
	void(*uv_lookup)(void *ptr, tfx_gpu_image_data_t *image_data, int offset);
} tfx_library_t;
#endif

typedef enum {
	tfx_template_override_user_data,
	tfx_template_override_user_data_all,
	tfx_template_override_update_callback,
	tfx_template_override_warmup_time,
	tfx_template_override_emitter_enabled,
	tfx_template_override_single_spawn_amount,
	tfx_template_override_global_graph_scale,
	tfx_template_override_emitter_graph_scale,
	tfx_template_override_gpu_capacity,
	tfx_template_override_gpu_key,
	tfx_template_override_gpu_location_count,
	tfx_template_override_gpu_sizing_rate,
	tfx_template_override_force_origin,
} tfx_template_override_type;

//A template setter call, kept so it can be replayed when a refresh rebuilds the template's clone
typedef struct tfx_template_override_s {
	tfx_template_override_type type;
	union {
		tfxU32 graph_index;
		tfxU32 force_index;
	};
	tfxKey path_hash;		//Key into the template's paths map
	union {
		void *user_data;
		void(*update_callback)(tfx_stage pm, tfxEffectID effect_index);
		float amount;
		tfxU32 count;
		bool enabled;
		float origin[3];	//Plain floats; tfx_vec3_t has a user-defined constructor
	};
} tfx_template_override_t;

#ifdef __cplusplus
typedef struct tfx_effect_template_s {
	tfxU32 magic;
	tfx_storage_map_t<tfx_effect_descriptor> paths;
	tfx_storage_map_t<tfx_template_override_t> overrides;
	tfx_effect_descriptor effect;				//Null between a tfx_ResetTemplate and the next prepare
	tfx_effect_descriptor original_effect;		//Null once the original has been deleted from the library
	tfx_library library;						//The library this is registered with, reachable when neither descriptor is
	tfxEffectTemplateFlags flags;
}tfx_effect_template_t;
#endif

typedef struct tfx_data_entry_s {
	tfx_data_type type;
	tfx_str64_t key;
	tfx_str512_t str_value;
	int int_value;
	tfx_rgba8_t color_value;
	bool bool_value;
	float float_value;
}tfx_data_entry_t;

//------------------------------------------------------------
//Section: Internal_Functions
//------------------------------------------------------------

#ifdef __cplusplus

//--------------------------------
//Internal functions used either by the library or editor
//--------------------------------
#define tfxMakeColorRampIndex(layer, y) ((layer & 0x00007FFF) << 16) + y
#define tfxColorRampIndex(id) (id & 0x0000FFFF)
#define tfxColorRampLayer(id) ((id & 0x7FFF0000) >> 16)
#define tfxFlagColorRampIDAsEdited(id) id |= 0x80000000
#define tfxColorRampIDWithoutEdited(id) (id & 0x7FFFFFFF)
#define tfxColorRampIsEdited(id) (id & 0x80000000)
//A stage keeps a separate bucket per effect sort key and layer, so ribbons from differently keyed effects or layers are never dispatched together
tfxINTERNAL inline tfxKey tfx__ribbon_bucket_key(tfxU32 segment_count, tfxU32 tessellation, tfxU32 sort_key, tfxU32 layer) {
	TFX_ASSERT(segment_count < (1u << 21) && tessellation <= tfxRIBBON_MAX_TESSELLATION);
	return ((tfxKey)sort_key << 32) | ((tfxKey)layer << 24) | ((tfxKey)tessellation << 21) | segment_count;
}
tfxINTERNAL inline tfxKey tfx__animation_ribbon_bucket_key(tfxU32 segment_count, tfxU32 tessellation, tfxU32 layer) { return ((tfxKey)layer << 32) | ((tfxKey)tessellation << 24) | segment_count; }
//Only a half pipe has anything to put across its width, every other ribbon builds with 1
tfxINTERNAL inline tfxU32 tfx__ribbon_effective_tessellation(const tfx_ribbon_emitter_properties_t *ribbon_properties) {
	if (ribbon_properties->angle_type != tfxRibbonShader_half_pipe) return 1u;
	return (tfx__Clamp(1u, (tfxU32)tfxRIBBON_MAX_TESSELLATION, ribbon_properties->bucket_info.tessellation));
}
tfxINTERNAL inline tfxParticleID tfx__make_particle_id(tfxU32 bank_index, tfxU32 particle_index) { return ((bank_index & 0x00000FFF) << 20) + particle_index; }
tfxINTERNAL inline tfxU32 tfx__particle_index(tfxParticleID id) { return id & 0x000FFFFF; }
tfxINTERNAL inline tfxU32 tfx__particle_bank(tfxParticleID id) { return (id & 0xFFF00000) >> 20; }
//An effect id is the slot's generation above the slot itself, so an id goes stale when its slot is freed
tfxINTERNAL inline tfxEffectID tfx__effect_id(tfx_stage pm, tfxU32 slot) { return slot | (pm->effect_generations[slot] << tfxEFFECT_SLOT_BITS); }
tfxINTERNAL inline tfxU32 tfx__effect_slot(tfxEffectID effect_id) { return effect_id & tfxEFFECT_SLOT_MASK; }
//A global force id packs slot in the low 8 bits and generation (starting at 1) in the upper 24 bits
tfxINTERNAL inline tfxU32 tfx__global_force_slot(tfxGlobalForceID force_id) { return force_id & tfxGLOBAL_FORCE_SLOT_MASK; }
tfxINTERNAL inline tfxU32 tfx__global_force_generation(tfxGlobalForceID force_id) { return force_id >> tfxGLOBAL_FORCE_SLOT_BITS; }
tfxINTERNAL inline tfxGlobalForceID tfx__make_global_force_id(tfxU32 slot, tfxU32 generation) { return (slot & tfxGLOBAL_FORCE_SLOT_MASK) | (generation << tfxGLOBAL_FORCE_SLOT_BITS); }
tfxINTERNAL inline void tfx__bump_global_force_generation(tfxU32 *generation) {
	tfxU32 next = (*generation + 1u) & tfxGLOBAL_FORCE_GEN_MASK;
	*generation = next ? next : 1u;
}
tfxINTERNAL inline bool tfx__global_force_id_in_range(tfxGlobalForceID force_id) {
	return force_id != tfxINVALID && tfx__global_force_generation(force_id) != 0 && tfx__global_force_slot(force_id) < tfxMAX_GLOBAL_FORCES;
}
tfxINTERNAL inline bool tfx__valid_global_force_id(tfx_stage stage, tfxGlobalForceID force_id) {
	if (!tfx__global_force_id_in_range(force_id)) {
		return false;
	}
	const tfxU32 slot = tfx__global_force_slot(force_id);
	return stage->requested_global_forces[slot].occupied && stage->requested_global_forces[slot].generation == tfx__global_force_generation(force_id);
}
tfxINTERNAL void tfx__apply_global_forces(tfx_stage stage);
tfxINTERNAL void tfx__resolve_stage_global_forces(tfx_stage stage, bool advance_clocks);
//The parent effect's hue in turns for an emitter, 0 when the emitter excludes itself from global hue
tfxINTERNAL inline float tfx__emitter_effect_hue(tfx_stage_t *pm, tfxU32 parent_index, tfxSharedEmitterFlags shared_flags) {
	return shared_flags & tfxSharedEmitterPropertyFlags_exclude_from_hue_adjustments ? 0.f : pm->effects[parent_index].hue;
}
//A spawn location id is the effect id in the upper 32 bits, then the slot's generation and the slot itself, so an id goes stale when its slot is reused
tfxINTERNAL inline tfxU32 tfx__spawn_location_local_id(tfxU32 slot, tfxU32 generation) { return slot | (generation << tfxSPAWN_LOCATION_SLOT_BITS); }
tfxINTERNAL inline tfxSpawnLocationID tfx__make_spawn_location_id(tfxEffectID effect_id, tfxU32 slot, tfxU32 generation) { return ((tfxU64)effect_id << 32) | tfx__spawn_location_local_id(slot, generation); }
tfxINTERNAL inline tfxEffectID tfx__spawn_location_effect_id(tfxSpawnLocationID location_id) { return (tfxEffectID)(location_id >> 32); }
tfxINTERNAL inline tfxU32 tfx__spawn_location_slot(tfxSpawnLocationID location_id) { return (tfxU32)location_id & tfxSPAWN_LOCATION_SLOT_MASK; }
tfxINTERNAL tfxU32 tfx__grab_particle_lists(tfx_stage pm, tfxKey emitter_hash, tfxU32 reserve_amount, tfxEmitterControlProfileFlags flags);
tfxINTERNAL tfxU32 tfx__grab_gpu_ribbon_emitter(tfx_stage pm);
tfxINTERNAL void tfx__free_gpu_emitter(tfx_stage pm, tfxU32 index);
tfxINTERNAL bool tfx__reserve_ribbon_budget(volatile tfxU32 *allocated, tfxU32 amount, tfxU32 limit);
tfxINTERNAL bool tfx__effect_emitters_fit(tfx_stage pm, tfx_effect_descriptor effect);
tfxINTERNAL tfxU32 tfx__grab_ribbon(tfx_stage pm, tfx_ribbon_bucket_t *bucket, tfx_ribbon_emitter_state_t *segment_count);
tfxINTERNAL void tfx__free_ribbon(tfx_stage pm, tfxKey bucket_id, tfxU32 ribbon_index);
tfxINTERNAL tfxU32 tfx__grab_particle_location_lists(tfx_stage pm, tfxKey emitter_hash, tfxU32 reserve_amount);
tfxINTERNAL void tfx__init_ribbon_segment_buffer(tfx_stage pm, tfxKey bucket_id, tfx_ribbon_bucket_info_t *bucket_info, tfxU32 sort_key, tfxU32 layer, tfxU32 tessellation);
tfxINTERNAL tfxKey tfx__ribbon_path_cache_key(tfx_library library, tfxU32 path_attributes, tfxU32 samples_per_segment);
tfxINTERNAL bool tfx__validate_package(tfx_package package);


tfxAPI_EDITOR void tfx__initialise_dictionary(tfx_data_types_dictionary_t *dictionary);
tfxAPI_EDITOR void tfx__initialise_graph_indexes();
tfxAPI_EDITOR float tfx__sample_graph(tfx_graph_t *graph, float t);
tfxAPI_EDITOR bool tfx__next_ribbon_bucket(tfx_stage pm, tfx_ribbon_dispatch_t *ribbon_dispatch);
tfxAPI_EDITOR void tfx__free_sprite_data(tfx_sprite_data_t *sprite_data);
tfxAPI_EDITOR tfxU32 tfx__create_emitter_path_attributes(tfx_effect_descriptor emitter);
tfxAPI_EDITOR bool tfx__is_root_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR tfx_vec3_t tfx__rotate_vector_quaternion(tfx_quaternion_t * q, tfx_vec3_t v);
tfxAPI_EDITOR tfx_quaternion_t tfx__euler_to_quaternion(float pitch, float yaw, float roll);
tfxAPI_EDITOR void tfx__wide_euler_to_packed_quaternion(tfxWideFloat pitch, tfxWideFloat yaw, tfxWideFloat roll, tfxWideInt *out_xy, tfxWideInt *out_zw);
tfxAPI_EDITOR inline tfx_rgba_t tfx__create_rgba_from_rgba8(tfx_rgba8_t c) { tfx_rgba_t color = { (float)c.r * tfxONE_DIV_255, (float)c.g * tfxONE_DIV_255, (float)c.b * tfxONE_DIV_255, (float)c.a * tfxONE_DIV_255 }; return color; }
tfxAPI_EDITOR void tfx__init_graph(tfx_graph_t *graph, tfxU32 node_bucket_size);

//--------------------------------
//Reading/Writing files
//--------------------------------
tfxAPI_EDITOR void tfx__read_entire_file(const char *file_name, tfx_stream buffer, bool terminate = false);

//--------------------------------
//Spawn maps
//--------------------------------
tfxAPI_EDITOR tfxKey tfx__spawn_map_hash(const tfxU8 *values, tfxU32 width, tfxU32 height);
//Adds the grid if the library doesn't have it yet and builds its points. Returns its key, or 0 if the size is out of range
tfxAPI_EDITOR tfxKey tfx__add_spawn_map(tfx_library library, const tfxU8 *values, tfxU32 width, tfxU32 height);
tfxAPI_EDITOR tfx_spawn_map_t *tfx__get_spawn_map(tfx_library library, tfxKey spawn_map_hash);
tfxINTERNAL void tfx__build_spawn_map(tfx_spawn_map_t *spawn_map);
tfxAPI_EDITOR bool tfx__read_spawn_map_line(tfx_library library, const char *line, tfxU32 length);
tfxINTERNAL void tfx__set_default_layers(tfx_library library);
tfxAPI_EDITOR bool tfx__read_layer_line(tfx_library library, const char *line, tfxU32 length, tfxU32 file_version);
tfxINTERNAL void tfx__copy_spawn_map(tfx_library source_library, tfx_library destination_library, tfxKey spawn_map_hash);
tfxINTERNAL void tfx__free_spawn_maps(tfx_library library);
tfxAPI_EDITOR tfxErrorFlags tfx__load_package_file(const char *file_name, tfx_package package);
tfxAPI_EDITOR tfxErrorFlags tfx__load_package_stream(tfx_stream stream, tfx_package package);
//Reads one named entry out of a package on disk without loading the whole package into memory
tfxAPI_EDITOR tfxErrorFlags tfx__load_file_from_package(const char *package_file_name, const char *entry_file_name, tfx_stream buffer);
//Materialises a folder library into an in memory package so that tfx__load_effect_library_package can consume it unchanged
//include_shape_files false reads effects.txt and leaves the images on disk, for callers that only need
//the shapes block's recorded hashes
tfxAPI_EDITOR tfxErrorFlags tfx__load_package_folder(const char *path, tfx_package package, bool include_shape_files = true);
tfxAPI_EDITOR tfx_package tfx__create_package(const char *file_path);
tfxAPI_EDITOR tfx_package_entry_info_t *tfx__get_package_file(tfx_package package, const char *name);
tfxAPI_EDITOR void tfx__add_entry_to_package(tfx_package package, tfx_package_entry_info_t file);
tfxAPI_EDITOR bool tfx__file_exists_in_package(tfx_package package, const char *file_name);
tfxAPI_EDITOR void tfx__free_package(tfx_package package);
tfxAPI_EDITOR void tfx__copy_data_to_stream(tfx_stream dst, const void *src, tfxU64 size);
tfxAPI_EDITOR void tfx__copy_stream(tfx_stream dst, tfx_stream src);

tfxAPI_EDITOR void tfx__split_string_stack(const char *s, int length, tfx_vector_t<tfx_str256_t> *pair, char delim = 61);
//The tag a block is written with, such as "[effect]" for tfxStartEffect and "[/effect]" for tfxEndEffect
tfxAPI_EDITOR const char *tfx__stream_context_tag(tfxU32 context);
//The context of a tag this build doesn't know, so the loaders skip its block as they skip an unknown number
#define tfxUNKNOWN_STREAM_CONTEXT 0xFFFFFFFFu
//True when the whole line is a block tag or, from files before version 12, the context's number
tfxAPI_EDITOR bool tfx__read_stream_context_line(const char *line, tfxU32 length, tfxU32 *context);
tfxAPI_EDITOR tfx_str256_t tfx__get_property_as_string(tfx_effect_descriptor effect, tfx_str256_t property_name);
tfxAPI_EDITOR void tfx__assign_property_from_string(tfx_effect_descriptor effect, tfx_str256_t property_name, const char *value);
tfxAPI_EDITOR void tfx__assign_property_line(tfx_effect_descriptor effect, tfx_vector_t<tfx_str256_t> *pair, tfxU32 file_version);
tfxAPI_EDITOR void tfx__assign_effector_property_u32(tfx_effect_descriptor effect, tfx_str256_t *field, tfxU32 value, tfxU32 file_version);
tfxAPI_EDITOR void tfx__assign_effector_property(tfx_effect_descriptor effect, tfx_str256_t *field, float value);
tfxAPI_EDITOR void tfx__assign_effector_property_bool(tfx_effect_descriptor effect, tfx_str256_t *field, bool value);
tfxAPI_EDITOR void tfx__assign_effector_property_int(tfx_effect_descriptor effect, tfx_str256_t *field, int value);
tfxAPI_EDITOR void tfx__assign_effector_property_str(tfx_effect_descriptor effect, tfx_str256_t *field, const char *value);
tfxAPI_EDITOR void tfx__assign_graph_node_data(tfx_effect_descriptor effect, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR void tfx__assign_graph_properties(tfx_effect_descriptor effect, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR float tfx__length_vec3(tfx_vec3_t const *v);
tfxAPI_EDITOR void tfx__catmull_rom_spline_3d_soa(const float *p_x, const float *p_y, const float *p_z, int p0, float t, float vec[3]);
tfxAPI_EDITOR float tfx__vec3_length_fast(tfx_vec3_t const *v);
tfxAPI_EDITOR void tfx__wide_transform_quaternion_vec3(const tfx_quaternion_t *q, tfxWideFloat *x, tfxWideFloat *y, tfxWideFloat *z);
tfxAPI_EDITOR tfxU32 tfx__pack16bit_sscaled(float x, float y, float max_value);
tfxAPI_EDITOR void tfx__transform_3d(tfx_vec3_t *out_local_rotations, float *out_scale, tfx_vec3_t *out_position, tfx_vec3_t *out_local_position, tfx_vec3_t *out_translation, tfx_quaternion_t *out_q, const tfx_quaternion_t *creation_rotation, tfx_effect_state_t *parent);
tfxAPI_EDITOR void tfx__update_emitter_control_profile(tfx_effect_descriptor emitter);

//Reads just the 64 byte header. Reports 0 for a package written before the version was recorded there.
tfxAPI_EDITOR tfxErrorFlags tfx__read_package_library_version(const char *path, tfxU32 *library_version);


tfxINTERNAL void tfx__update_library_control_profiles(tfx_library library);
tfxINTERNAL tfxU64 tfx__pack16bit_quaternion(tfx_quaternion_t v);
tfxAPI_EDITOR tfxU64 tfx__pack16bit_quaternion_for_gpu(tfx_quaternion_t q);
tfxAPI_EDITOR tfx_quaternion_t tfx__unpack16bit_quaternion_from_gpu(tfxU64 q);
tfxINTERNAL tfxWideInt tfx__wide_pack8bitunorm_xyz(tfxWideFloat const &v_x, tfxWideFloat const &v_y, tfxWideFloat const &v_z);
tfxINTERNAL void tfx__wide_unpack16bit(tfxWideInt xy, tfxWideInt zw, tfxWideFloat &x, tfxWideFloat &y, tfxWideFloat &z, tfxWideFloat &w);
tfxINTERNAL tfx_quaternion_t tfx__unpack16bit_quaternion(tfxU64 in);
tfxINTERNAL tfx_vec3_t tfx__get_emission_direction_3d(tfx_stage pm, tfx_library library, tfx_random_t *random, tfx_particle_emitter_state_t &emitter, float emission_pitch, float emission_yaw, float emission_range, tfx_vec3_t spawn_offset, tfx_vec3_t shape_scale, const tfx_emission_step_t *emission_step);
tfxINTERNAL tfx_vec3_t tfx__orient_emission_direction(const tfx_particle_emitter_state_t &emitter, tfx_emission_type emission_type, tfx_vec3_t to_handle, float emission_pitch, float emission_yaw, const tfx_emission_step_t *emission_step);
tfxINTERNAL tfx_quaternion_t tfx__get_path_rotation_3d(tfx_random_t *random, float range, float pitch, float yaw, bool y_axis_only);
tfxINTERNAL tfxU32 tfx__permute_index(tfxU32 index, tfxU32 length, tfxU32 seed);
tfxINTERNAL void tfx__begin_angle_steps(tfx_angle_step_iterator_t *iterator, const tfx_angle_steps_t *steps, float range, float centre, tfxU32 ordinal, tfxU32 seed);
tfxINTERNAL tfxU32 tfx__next_angle_step_division(tfx_angle_step_iterator_t *iterator);
tfxAPI_EDITOR tfx_emission_step_layout tfx__get_emission_step_layout(const tfx_angle_steps_t *steps);
tfxAPI_EDITOR void tfx__set_emission_step_layout(tfx_angle_steps_t *steps, tfx_emission_step_layout layout);
tfxINTERNAL float tfx__next_angle_step(tfx_angle_step_iterator_t *iterator, tfx_random_t *random);
tfxINTERNAL tfx_quaternion_t tfx__get_stepped_path_rotation(const tfx_path_settings_t *settings, tfxU32 ordinal, tfxU32 seed, tfx_random_t *random);
tfxINTERNAL tfx_vec3_t tfx__cylinder_surface_normal(float x, float z, float width, float depth);
tfxINTERNAL tfx_vec3_t tfx__ellipse_surface_normal(float x, float y, float z, float width, float height, float depth);
tfxAPI_EDITOR tfx_vec3_t tfx__catmull_rom_spline_gradient_3d_soa(const float *px, const float *py, const float *pz, float t);
tfxAPI_EDITOR void tfx__wide_catmull_rom_spline_3d(tfxWideArrayi *pi, tfxWideFloat t, float *x, float *y, float *z, tfxWideFloat *vx, tfxWideFloat *vy, tfxWideFloat *vz);
tfxINTERNAL float tfx__length_vec3_nosqr(tfx_vec3_t const *v);
tfxINTERNAL void tfx__assign_effector_property_u64(tfx_effect_descriptor effect, tfx_str256_t *field, tfxU64 value, tfxU32 file_version);

//--------------------------------
//Effect_manager_functions
//--------------------------------
tfxINTERNAL void tfx__simulate_effect_spawn(tfx_stage pm, tfx_effect_index_t effect_index, tfxU32 next_buffer);
tfxINTERNAL void tfx__simulate_emitter_control(tfx_stage pm, tfxU32 index, bool is_recording);
tfxINTERNAL void tfx__simulate_emitter_age(tfx_stage pm, tfxU32 index);
tfxINTERNAL void tfx__set_stage_timings(tfx_stage stage, double elapsed_time, double max_frame_length);
tfxAPI_EDITOR void tfx__update_stage(void *data);
//Signal the persistent update thread to exit and join it. Safe to call on a stage whose
//thread was never started. Call only after the in-flight update has been drained.
tfxINTERNAL void tfx__shutdown_update_thread(tfx_stage pm);
//Block until the in-flight update (if any) has finished. Must be called with
//update_thread_mutex held.
//
//This used to join the update thread, which both waited for the work AND disposed of the
//thread. Now the thread outlives the update, so waiting means waiting on the condition
//variable the worker signals when it clears update_thread_active. Every caller that
//previously relied on "the update is done when this returns" still gets exactly that, so
//the 16 call sites are unaffected.
//
//The wait is a predicate loop, not a single wait: condition variables permit spurious
//wakeups, and a lost wakeup is possible in the other direction too (the worker can finish
//before anyone waits). Re-testing update_thread_active covers both.
tfxINTERNAL inline void tfx__wait_for_stage_update_locked(tfx_stage pm) {
	while (pm->update_thread_active) {
		tfx__sync_wait_empty(&pm->update_thread_mutex);
	}
}
tfxINTERNAL inline void tfx__wait_for_stage_update(tfx_stage pm) {
	tfx__sync_lock(&pm->update_thread_mutex);
	tfx__wait_for_stage_update_locked(pm);
	tfx__sync_unlock(&pm->update_thread_mutex);
}
//If another thread is currently recording sprite data on this stage, block until
//it finishes. Re-entrant calls from the recording thread itself pass through
//immediately (the editor's sprite data recording calls tfx_ReconfigureStage
//and tfx_ClearStage while the recording flag is still set).
tfxINTERNAL inline bool tfx__is_recording_on_another_thread(tfx_stage pm) {
	tfx__sync_lock(&pm->update_thread_mutex);
	bool recording = (pm->flags & tfxStageFlags_recording_sprites) != 0
		&& !tfx__thread_id_equal(pm->recording_thread_id, tfx__current_thread_id());
	tfx__sync_unlock(&pm->update_thread_mutex);
	return recording;
}
tfxINTERNAL inline void tfx__wait_for_external_recording(tfx_stage pm) {
	while (tfx__is_recording_on_another_thread(pm)) {
		tfx__thread_sleep_ms(1);
	}
}
#ifdef _WIN32
unsigned TFX_THREAD_CALL tfx__update_stage_thread(void *data);
#else
void *tfx__update_stage_thread(void *data);
#endif
tfxAPI_EDITOR void tfx__update_emitter_state_flags(tfx_effect_descriptor emitter);

//--------------------------------
//Graph functions
//Mainly used by the editor to edit graphs so these are kind of API functions but you wouldn't generally use these outside of the particle editor
//--------------------------------
tfxAPI_EDITOR void tfx__init_paths_soa(tfx_soa_buffer_t *buffer, tfx_path_nodes_soa_t *soa, tfxU32 reserve_amount);
tfxAPI_EDITOR void tfx__init_emitter_properties(tfx_particle_emitter_properties_t *properties);
tfxAPI_EDITOR tfx_attribute_node_t *tfx__add_graph_node_values(tfx_graph_t *graph, float frame, float value, tfxAttributeNodeFlags flags = 0, float x1 = 0, float y1 = 0, float x2 = 0, float y2 = 0);
tfxAPI_EDITOR float tfx__get_graph_value_by_age(tfx_graph_t *graph, float age);
tfxAPI_EDITOR float tfx__get_linear_graph_value_by_percent_of_life(tfx_graph_t *graph, float t);
tfxAPI_EDITOR tfx_attribute_node_t *tfx__get_graph_first_node(tfx_graph_t *graph);
tfxAPI_EDITOR float tfx__get_graph_first_value(tfx_graph_t *graph);
tfxAPI_EDITOR float tfx__get_graph_last_value(tfx_graph_t *graph);
tfxAPI_EDITOR void tfx__reset_graph(tfx_graph_t *graph, float first_node_value, tfx_graph_preset preset, bool add_node = true, float max_frames = 0);
tfxAPI_EDITOR void tfx__reset_lod_graph(tfx_graph_t *graph, tfx_graph_type type);
tfxAPI_EDITOR void tfx__clear_graph_to_one(tfx_graph_t *graph, float value);
tfxAPI_EDITOR void tfx__free_graph(tfx_graph_t *graph);
tfxAPI_EDITOR void tfx__copy_graph(tfx_graph_t *graph, tfx_graph_t *to, bool include_types);
tfxAPI_EDITOR bool tfx__sort_graph(tfx_graph_t *graph);
tfxAPI_EDITOR bool tfx__is_lerp_graph(tfx_graph_t *graph);
tfxAPI_EDITOR void tfx__multiply_all_graph_values(tfx_graph_t *graph, float scalar);
tfxAPI_EDITOR void tfx__update_lerp_graph(tfx_graph_t *graph);
tfxAPI_EDITOR void tfx__update_lerp_graphs_of_effect(tfx_effect_descriptor effect, bool include_children);
tfxAPI_EDITOR bool tfx__edit_color_ramp_bitmap(tfx_library library, tfx_graph_list_t *graph_list);
tfxAPI_EDITOR void tfx__reindex_graph(tfx_graph_t *graph);
tfxAPI_EDITOR float tfx__get_graph_max_value(tfx_graph_t *graph);
tfxAPI_EDITOR tfx_vec2_t tfx__get_max_graph_values(tfx_graph_preset preset);
tfxAPI_EDITOR tfx_vec2_t tfx__get_min_graph_values(tfx_graph_preset preset);
tfxAPI_EDITOR tfx_vec2_t tfx__get_max_graph_curve_values(tfx_graph_preset preset);
tfxAPI_EDITOR tfx_vec2_t tfx__get_min_graph_curve_values(tfx_graph_preset preset);
tfxAPI_EDITOR bool tfx__graph_curves_can_overshoot(tfx_graph_preset preset);
tfxAPI_EDITOR void tfx__update_graph_wide_oscillator(tfx_graph_t *graph);
tfxAPI_EDITOR void tfx__init_emitter_force(tfx_force_t *force);
tfxAPI_EDITOR void tfx__set_emitter_force_type(tfx_force_t *force, tfx_force_type type);
tfxAPI_EDITOR void tfx__get_vortex_fluctuation(const tfx_force_t *force, float active_seconds, float frame_seconds, tfx_vortex_fluctuation_t *fluctuation);
tfxINTERNAL void tfx__get_vortex_fluctuation_motion(const tfx_force_t *force, float frame_seconds, tfx_vortex_fluctuation_motion_t *motion);
tfxAPI_EDITOR tfx_force_t *tfx__add_emitter_force(tfx_effect_descriptor emitter, tfx_force_type type);
tfxAPI_EDITOR void tfx__reset_force_graphs(tfx_library library, tfxU32 graph_list_index, bool add_node = true);
tfxAPI_EDITOR void tfx__assign_force_line(tfx_effect_descriptor emitter, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR void tfx__assign_force_graph_node_data(tfx_effect_descriptor emitter, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR void tfx__assign_force_graph_properties(tfx_effect_descriptor emitter, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR void tfx__set_bookmark_name(tfx_bookmark_t *bookmark, const char *name);
tfxAPI_EDITOR void tfx__assign_bookmark_line(tfx_effect_descriptor effect, tfx_vector_t<tfx_str256_t> *values);
tfxAPI_EDITOR tfxU32 tfx__effect_bookmark_count(tfx_effect_descriptor effect);
tfxAPI_EDITOR tfxU32 tfx__sort_effect_bookmarks(tfx_effect_descriptor effect, tfxU32 moved_index);
tfxAPI_EDITOR void tfx__repack_effect_bookmarks(tfx_effect_descriptor effect);
tfxINTERNAL void tfx__assign_graph_property_values(tfx_graph_t *graph, tfx_vector_t<tfx_str256_t> *values);
tfxINTERNAL void tfx__add_graph_node(tfx_graph_t *graph, tfx_attribute_node_t *node);
tfxINTERNAL float tfx__get_graph_min_value(tfx_graph_t *graph);
tfxINTERNAL float tfx__get_graph_last_frame(tfx_graph_t *graph, float udpate_frequence);
tfxAPI_EDITOR void tfx__clear_graph(tfx_graph_t *graph);
tfxINTERNAL bool tfx__gpu_overtime_graph(tfx_graph_t *graph);
tfxINTERNAL tfx_bitmap_t tfx__create_bitmap(int width, int height, tfx_color_format format);
tfxINTERNAL void tfx__plot_bitmap_rgba16f(tfx_bitmap_t *image, int x, int y, tfx_rgba16f_t color);
tfxINTERNAL void tfx__free_bitmap(tfx_bitmap_t *bitmap);
tfxINTERNAL void tfx__plot_color_ramp(tfx_graph_list_t *graph_list, tfx_bitmap_t *bitmap, tfxU32 y);
tfxINTERNAL void tfx__create_color_ramp_bitmaps(tfx_library library);
tfxINTERNAL void tfx__maybe_insert_color_ramp_bitmap(tfx_library library, tfx_graph_list_t *list);
tfxINTERNAL tfxU32 tfx__add_color_ramp_to_bitmap(tfx_color_ramp_bitmap_data_t *ramp_data, tfx_graph_list_t *graph_list);
tfxINTERNAL void tfx__color_ramp_layer_changed(tfx_library library, tfxU32 layer);
tfxINTERNAL void tfx__release_global_ramp_layers(tfx_library library, tfxU32 keep_count, tfxU32 version);
//Where this update's first spawn falls, as a fraction of the update: one step on from the last spawn, which the remainder places relative to the end of
//the update it was measured in. An update of another length rescales that, or a long update after short ones spawns only part of its length
tfxINTERNAL inline double tfx__spawn_tween(double remainder, double previous_step, double previous_frame_length, double step, double frame_length) {
	if (step == previous_step && frame_length == previous_frame_length) {
		return remainder;
	}
	if (frame_length == previous_frame_length || previous_frame_length <= 0.0 || frame_length <= 0.0) {
		return remainder - (previous_step - step);
	}
	return (remainder - previous_step) * (previous_frame_length / frame_length) + step;
}
tfxINTERNAL inline tfxU32 tfx__stage_property_base(tfx_stage pm, tfx_library library) { return pm->info.global_library_indexes ? library->global_property_base : 0; }
tfxINTERNAL inline tfxU32 tfx__stage_shape_base(tfx_stage pm, tfx_library library) { return pm->info.global_library_indexes ? library->global_shape_base : 0; }
tfxINTERNAL inline tfxU32 tfx__stage_ramp_layer(tfx_stage pm, tfx_library library, tfxU32 local_layer) {
	if (!pm->info.global_library_indexes) {
		return local_layer;
	}
	TFX_ASSERT(local_layer < library->global_ramp_layers.current_size);	//The layer has no global slot, call tfx_UpdateGlobalGPUData after changing a library and before updating the stage
	return local_layer < library->global_ramp_layers.current_size ? library->global_ramp_layers[local_layer] : 0;
}
tfxINTERNAL void tfx__copy_emitter_color_ramp_to_animation_manager(tfx_animation_manager animation_manager, tfxU32 properties_index, tfx_graph_list_t *graph_list);
tfxINTERNAL void tfx__copy_ribbon_color_ramp_to_animation_manager(tfx_animation_manager animation_manager, tfxU32 properties_index, tfx_graph_list_t *graph_list);
tfxINTERNAL float tfx__get_max_life(tfx_effect_descriptor e);
tfxAPI_EDITOR float tfx__sample_multi_node_graph(tfx_graph_t *graph, float frame, double osc_t);
//Editor only. The effect keeps updating as though it were age ms old: its age wraps by its loop length, and each emitter takes
//max(age - delay_spawning, 0) wrapped by its own loop length. Same threading rule as the other effect setters
tfxAPI_EDITOR void tfx__hold_effect_age(tfx_stage pm, tfxEffectID effect_id, float age);
//Editor only. The effect carries on ageing from wherever it was held
tfxAPI_EDITOR void tfx__release_effect_age(tfx_stage pm, tfxEffectID effect_id);
//Editor only. An emitter's age at effect_age ms on its effect's clock, before any loop wrap. It waits out delay_spawning at the start of every
//effect loop with its age standing still, then wraps by its own loop length. Held emitters and the editor's path view both age emitters with it
tfxAPI_EDITOR float tfx__delayed_emitter_age(float effect_age, float effect_loop_length, float delay_spawning, float emitter_loop_length);
//Editor only. A path keeps the rotation it started with, so an edit to the path's rotation settings only reaches a running emitter through this.
//Gives each live path the rotation it would have started with under the current settings. Call after tfx_CompleteStageWork
tfxAPI_EDITOR void tfx__refresh_path_slot_rotations(tfx_particle_emitter_state_t *emitter);

//---- GPU compute particle buffer management functions ----
tfxINTERNAL tfxU32 tfx__compute_max_gpu_particles(tfx_effect_descriptor child);
tfxAPI_EDITOR void tfx__sanitize_gpu_emitter(tfx_effect_descriptor emitter);
tfxINTERNAL void   tfx__init_gpu_pool(tfx_stage pm);
tfxINTERNAL void   tfx__assign_emitter_to_gpu_group(tfx_stage pm, tfxU32 emitter_index, tfx_effect_descriptor emitter_descriptor);
tfxINTERNAL void   tfx__release_gpu_group(tfx_stage pm, tfx_particle_emitter_state_t *emitter);
tfxINTERNAL tfxU32 tfx__advance_gpu_group(tfx_stage pm, tfx_particle_emitter_state_t *emitter);
tfxINTERNAL void   tfx__begin_gpu_frame(tfx_stage pm);
tfxINTERNAL void   tfx__record_gpu_groups(tfx_stage pm);
//The frame an emitter's forces are resolved in for one tick, shared by the CPU control setup and the GPU force rows
typedef struct tfx_force_space_s {
	tfx_particle_emitter_state_t *emitter;
	tfx_effect_state_t *parent_effect;
	tfx_quaternion_t inverse_emitter_rotation;
	float overall_scale;
	float bank_units_scale;				//Authored distances into the bank's units: 1 for a relative bank, overall_scale for a world one
	float frame_seconds;
	bool to_local_space;
} tfx_force_space_t;

tfxINTERNAL void   tfx__resolve_noise_force(const tfx_force_t *force, tfx_particle_emitter_state_t *emitter, tfx_effect_state_t *parent_effect, tfx_quaternion_t *inverse_emitter_rotation, bool to_local_space, float overall_scale, tfx_resolved_noise_force_t *resolved_noise);
tfxINTERNAL bool   tfx__noise_gains(float noise_speed_bias, float *swerve_gain_minus_one, float *speed_gain_minus_swerve_gain);
tfxINTERNAL void   tfx__get_force_space(tfx_stage pm, tfx_particle_emitter_state_t *emitter, float overall_scale, tfx_force_space_t *space);
tfxINTERNAL bool   tfx__resolve_wind_force(const tfx_force_t *force, tfx_force_space_t *space, float strength, tfx_vec3_t *summed_medium);
tfxINTERNAL bool   tfx__resolve_position_force(const tfx_force_t *force, tfx_force_space_t *space, float strength, bool timed_per_location, tfx_resolved_position_force_t *resolved);
tfxINTERNAL float  tfx__sample_motion_randomness_base(tfx_particle_emitter_state_t *emitter);
tfxINTERNAL const tfx_force_t *tfx__get_enabled_noise_force(const tfx_particle_emitter_properties_t *properties);
tfxINTERNAL void   tfx__pack_gpu_group(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void   tfx__layout_gpu_instances(tfx_stage pm);
tfxINTERNAL void   tfx__free_gpu_groups(tfx_stage pm);
tfxINTERNAL void   tfx__clear_gpu_groups(tfx_stage pm);
//---- end GPU compute particle buffer management functions ----

//Node Manipulation
tfxAPI_EDITOR void tfx__unset_curves(tfx_graph_t *graph, tfxU32 index);
tfxAPI_EDITOR bool tfx__node_curves_are_initialised(tfx_attribute_node_t *node);
tfxAPI_EDITOR bool tfx__set_node_curve_initialised(tfx_attribute_node_t *node);
tfxAPI_EDITOR bool tfx__is_color_graph_type(tfx_graph_type type);
tfxAPI_EDITOR void tfx__clamp_node(tfx_graph_t *graph, tfx_attribute_node_t *node);
tfxAPI_EDITOR bool tfx__curve_stays_in_graph_range(tfx_graph_t *graph, float p0, float c1, float c2, float p3);
tfxAPI_EDITOR void tfx__constrain_curve_segment(tfx_graph_t *graph, tfx_attribute_node_t *left_node, tfx_attribute_node_t *right_node);
tfxAPI_EDITOR void tfx__constrain_graph_curves(tfx_graph_t *graph);

//--------------------------------
//Grouped graph struct functions
//--------------------------------
tfxINTERNAL inline tfx_graph_t *tfx__get_descriptor_graph(tfx_effect_descriptor effect, tfxU32 graph_index) {
	return &effect->library->graphs[effect->state_properties.graph_list_index].graphs[graph_index];
}
tfxAPI_EDITOR void tfx__initialise_path(tfx_emitter_path_t *path);
tfxAPI_EDITOR void tfx__build_path_nodes(tfx_emitter_path_t *path);
tfxAPI_EDITOR void tfx__build_path_arc_lengths(tfx_emitter_path_t *path);
tfxINTERNAL void tfx__migrate_ribbon_clip_graphs(tfx_library library);
tfxINTERNAL tfxU32 tfx__get_ribbon_samples_per_segment(tfx_graph_list_t *graphs);
//tfx_gpu_ribbon_emitter_t's angle_type: [lighting << 8 | angle type], with tfxLIGHTING_UNLIT_LAYER from the layer's flags
tfxINTERNAL tfxU32 tfx__ribbon_gpu_angle_type(tfx_library library, tfxU32 layer, const tfx_ribbon_emitter_properties_t *ribbon_properties);
tfxAPI_EDITOR void tfx__sample_path_into_segments(tfx_emitter_path_t *path, tfx_ribbon_segment_t *segments, tfxU32 segment_count);
tfxINTERNAL tfxU32 tfx__pack_octahedral_normal(tfx_vec3_t normal);
tfxINTERNAL void tfx__compute_ribbon_segment_frames(tfx_ribbon_segment_t *segments, tfxU32 sample_count);
tfxAPI_EDITOR tfxU32 tfx__add_emitter_path_attributes(tfx_library library);
//An initialised, empty path slot, reused from the free list when there is one
tfxAPI_EDITOR tfxU32 tfx__allocate_library_path(tfx_library library);
tfxINTERNAL void tfx__free_library_path(tfx_library library, tfxU32 index);
tfxAPI_EDITOR void tfx__copy_path(tfx_emitter_path_t *src, const char *name, tfx_emitter_path_t *emitter_path);
tfxAPI_EDITOR bool tfx__remove_library_shape(tfx_library library, tfxKey image_hash);
tfxAPI_EDITOR void tfx__update_library_effect_paths(tfx_library library);
tfxAPI_EDITOR void tfx__reindex_library(tfx_library library);
tfxAPI_EDITOR void tfx__update_library_particle_shape_references(tfx_library library, tfxKey default_hash);
tfxAPI_EDITOR void tfx__add_library_effect_graphs(tfx_library library, tfx_effect_descriptor effect);
tfxAPI_EDITOR tfxU32 tfx__add_library_transform_graphs(tfx_library library);
tfxAPI_EDITOR tfxU32 tfx__add_library_sprite_data_settings(tfx_library library, tfx_effect_descriptor effect);
tfxAPI_EDITOR tfxU32 tfx__add_library_preview_camera_settings_effect(tfx_library library, tfx_effect_descriptor effect);
tfxAPI_EDITOR tfxU32 tfx__allocate_library_particle_emitter_properties(tfx_library library);
tfxAPI_EDITOR tfxU32 tfx__allocate_library_shared_properties(tfx_library library);
tfxAPI_EDITOR tfxU32 tfx__allocate_library_ribbon_emitter_properties(tfx_library library);
tfxAPI_EDITOR tfxU32 tfx__allocate_library_particle_gpu_properties(tfx_library library);
tfxAPI_EDITOR void tfx__update_library_compute_nodes();
tfxAPI_EDITOR void tfx__update_library_emitter_compute_nodes(tfx_effect_descriptor_t *emitter);
tfxAPI_EDITOR void tfx__update_all_library_graphs(tfx_library library);
tfxAPI_EDITOR void tfx__update_emitter_gpu_properties(tfx_effect_descriptor emitter);
tfxAPI_EDITOR void tfx__update_emitter_image_index(tfx_effect_descriptor emitter);
tfxAPI_EDITOR void tfx__update_library_image_indexes(tfx_library library);
tfxAPI_EDITOR void tfx__update_all_library_gpu_properties(tfx_library library);
tfxAPI_EDITOR bool tfx__update_library_color_graphs(tfx_library library, tfxU32 index);
tfxAPI_EDITOR void tfx__init_library(tfx_library library);
tfxAPI_EDITOR bool tfx__is_valid_effect_key(tfx_library library, tfxKey key);
tfxAPI_EDITOR tfx_effect_descriptor tfx__get_library_effect_by_key(tfx_library library, tfxKey key);
//Adds an effect's recording, or sprite_data in its place, to an animation manager. Only the editor records effects
tfxAPI_EDITOR void tfx_AddSpriteData(tfx_animation_manager animation_manager, tfx_effect_descriptor effect, tfx_sprite_data_t *sprite_data);
tfxAPI_EDITOR tfxU32 tfx__add_library_graphs(tfx_library library, tfx_effect_descriptor_type type);
tfxAPI_EDITOR void tfx__copy_graph_list(tfx_graph_list_t *src, tfx_graph_list_t *dst);
tfxAPI_EDITOR tfxU32 tfx__clone_library_particle_emitter_properties(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxAPI_EDITOR tfxU32 tfx__clone_library_gpu_particle_properties(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxAPI_EDITOR tfxU32 tfx__clone_library_ribbon_emitter_properties(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxAPI_EDITOR tfxU32 tfx__clone_library_shared_properties(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxINTERNAL void tfx__set_effect_library_paths(tfx_effect_descriptor effect);
tfxINTERNAL void tfx__add_library_path(tfx_library library, tfx_effect_descriptor effect_emitter, const char *path, bool skip_existing);
tfxINTERNAL void tfx__free_library_graphs(tfx_graph_list_t *graph_list);
tfxAPI_EDITOR void tfx__free_library_graph_list(tfx_library library, tfxU32 index);
tfxAPI_EDITOR void tfx__free_library_property_slots(tfx_library library, tfx_effect_descriptor_type type, tfx_common_state_properties_t *state_properties);
tfxINTERNAL void tfx__free_library_properties(tfx_effect_descriptor descriptor);
tfxINTERNAL void tfx__free_library_emitter_properties(tfx_library library, tfxU32 index);
tfxINTERNAL void tfx__free_library_particle_gpu_properties(tfx_library library, tfxU32 index);
tfxINTERNAL void tfx__free_library_ribbon_properties(tfx_library library, tfxU32 index);
tfxINTERNAL void tfx__free_library_shared_properties(tfx_library library, tfxU32 index);
tfxINTERNAL tfxU32 tfx__clone_library_graph_list(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxINTERNAL tfxU32 tfx__clone_library_transform_graph_list(tfx_library library, tfxU32 source_index, tfx_library destination_library);
tfxINTERNAL bool tfx__name_exists(tfx_vector_t<tfx_effect_descriptor> *list, const char *name);
tfxINTERNAL tfx_str64_t tfx__find_new_effect_name(tfx_vector_t<tfx_effect_descriptor> *list, const tfx_str64_t *effect_name);
tfxINTERNAL tfx_str256_t tfx__find_new_path_name(tfx_library library, const char *path);

//Effect/Emitter functions
tfxAPI_EDITOR tfx_particle_emitter_properties_t *tfx__get_particle_emitter_properties(tfx_effect_descriptor e);
tfxAPI_EDITOR tfx_gpu_particle_properties_t *tfx__get_gpu_particle_properties(tfx_effect_descriptor e);
tfxAPI_EDITOR tfx_shared_properties_t *tfx__get_shared_emitter_properties(tfx_effect_descriptor e);
tfxAPI_EDITOR tfx_ribbon_emitter_properties_t *tfx__get_ribbon_emitter_properties(tfx_effect_descriptor e);
tfxAPI_EDITOR tfx_effect_descriptor tfx__add_emitter_to_effect(tfx_effect_descriptor effect, tfx_effect_descriptor e, tfx_effect_descriptor_type type);
tfxAPI_EDITOR tfx_effect_descriptor tfx__add_effect_to_emitter(tfx_effect_descriptor effect, tfx_effect_descriptor e);
tfxAPI_EDITOR tfxU32 tfx__count_all_effects(tfx_effect_descriptor effect, tfxU32 amount);
tfxAPI_EDITOR tfx_effect_descriptor tfx__get_root_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__reindex_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__free_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__clear_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__reset_effect_graphs(tfx_effect_descriptor effect, bool add_node = true);
tfxAPI_EDITOR void tfx__reset_transform_graphs(tfx_effect_descriptor effect, bool add_node = true);
tfxAPI_EDITOR void tfx__reset_emitter_graphs(tfx_effect_descriptor effect, bool add_node = true);
tfxAPI_EDITOR void tfx__reset_ribbon_graphs(tfx_effect_descriptor effect, bool add_node = true);
tfxAPI_EDITOR void tfx__update_emitter_max_life(tfx_effect_descriptor effect);
tfxAPI_EDITOR tfx_graph_t *tfx__get_effect_graph_by_index(tfx_effect_descriptor effect, tfxU32 index);
tfxAPI_EDITOR tfx_graph_list_t *tfx__get_library_graph_list(tfx_library_t *library, tfxU32 index);
tfxAPI_EDITOR void tfx__initialise_unitialised_graphs(tfx_effect_descriptor effect);
tfxAPI_EDITOR tfx_effect_descriptor tfx__begin_folder_block(tfx_library library, int uid);
tfxAPI_EDITOR tfx_effect_descriptor tfx__begin_effect_block(tfx_library library, int uid);
tfxAPI_EDITOR tfx_effect_descriptor tfx__begin_emitter_block(tfx_library library, int uid);
tfxAPI_EDITOR tfx_effect_descriptor tfx__begin_ribbon_block(tfx_library library, int uid);
tfxAPI_EDITOR tfxU32 tfx__begin_morph_path_block(tfx_effect_descriptor ribbon);
tfxAPI_EDITOR void tfx__end_morph_path_block(tfx_effect_descriptor ribbon, tfxU32 primary_path);
tfxAPI_EDITOR void tfx__end_emitter_block(tfx_effect_descriptor emitter, tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__end_ribbon_block(tfx_effect_descriptor ribbon, tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__end_effect_block(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__update_library_after_adding_effects(tfx_library library);
tfxAPI_EDITOR bool tfx__names_match_ignoring_case(const char *left, const char *right);
tfxAPI_EDITOR tfx_effect_descriptor tfx__clone_effect_into_library(tfx_effect_descriptor effect_to_clone, tfx_effect_descriptor root_parent, tfx_library destination_library, tfxEffectCloningFlags flags = 0);
tfxAPI_EDITOR void tfx__overwrite_effect(tfx_effect_descriptor src, tfx_effect_descriptor *dst);
tfxINTERNAL void tfx__overwrite_effect_with_flags(tfx_effect_descriptor src, tfx_effect_descriptor *dst, tfxEffectCloningFlags extra_flags);
//Call before freeing or overwriting a template's clone, so the ramp rows and lookup blocks it owns can be reused
tfxINTERNAL void tfx__release_template_gpu_data(tfx_effect_descriptor template_effect);
tfxINTERNAL void tfx__unshare_template_color_ramp(tfx_effect_descriptor emitter);
tfxINTERNAL void tfx__unshare_template_graph_lookups(tfx_effect_descriptor emitter);
tfxAPI_EDITOR void tfx__enable_all_emitters(tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__disable_all_emitters(tfx_effect_descriptor effect);
tfxAPI_EDITOR bool tfx__is_descriptor_hidden(tfx_effect_descriptor descriptor);
tfxAPI_EDITOR bool tfx__is_finite_effect(tfx_effect_descriptor effect);
tfxAPI_EDITOR float tfx__get_effect_lifetime(tfx_effect_descriptor effect, float step_size);
tfxAPI_EDITOR bool tfx__is_emitter_type(tfx_effect_descriptor emitter);
tfxAPI_EDITOR bool tfx__has_emission_range(tfx_effect_descriptor emitter);
tfxAPI_EDITOR float tfx__get_effect_highest_loop_length(tfx_effect_descriptor effect);

//The sibling an Other Emitter or Spawn on Ribbon emitter spawns from, or nullptr. Pairs are always siblings matched on path hash, so a
//template's detached clone finds its own source without the library's paths
tfxAPI_EDITOR tfx_effect_descriptor tfx__get_paired_emitter(tfx_effect_descriptor emitter);
tfxINTERNAL void tfx__store_paired_emitters(tfx_effect_descriptor effect, tfx_vector_t<tfx_paired_emitter_t> *paired_emitters);
tfxINTERNAL void tfx__remap_paired_emitters(tfx_effect_descriptor emitter_cloned, tfx_effect_descriptor clone);
tfxAPI_EDITOR void tfx__clone_effect(tfx_effect_descriptor effect_to_clone, tfx_effect_descriptor clone, tfx_library destination_library, tfxEffectCloningFlags flags = 0);
tfxINTERNAL void tfx__swap_depth_index(tfx_depth_index_t *left, tfx_depth_index_t *right);
tfxINTERNAL bool tfx__is_ordered_effect_state(tfx_effect_state_t *effect);
tfxINTERNAL void tfx__assign_sprite_data_metrics_property_u32(tfx_sprite_data_metrics_t *metrics, tfx_str256_t *field, tfxU32 value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_sprite_data_metrics_property_float(tfx_sprite_data_metrics_t *metrics, tfx_str256_t *field, float value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_sprite_data_metrics_property_str(tfx_sprite_data_metrics_t *metrics, tfx_str256_t *field, const char *value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_frame_meta_property_u32(tfx_frame_meta_t *metrics, tfx_str256_t *field, tfxU32 value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_frame_meta_property_vec3(tfx_frame_meta_t *metrics, tfx_str256_t *field, tfx_vec3_t value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_animation_emitter_property_u32(tfx_gpu_particle_properties_t *properties, tfx_str256_t *field, tfxU32 value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_animation_emitter_property_float(tfx_gpu_particle_properties_t *properties, tfx_str256_t *field, float value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_animation_emitter_property_vec2(tfx_gpu_particle_properties_t *properties, tfx_str256_t *field, tfx_vec2_t value, tfxU32 file_version);
tfxINTERNAL void tfx__assign_node_data(tfx_attribute_node_t *node, tfx_vector_t<tfx_str256_t> *values);
tfxINTERNAL tfx_vec3_t tfx__str_to_vec3(tfx_vector_t<tfx_str256_t> *str);
tfxINTERNAL tfx_vec2_t tfx__str_to_vec2(tfx_vector_t<tfx_str256_t> *str);

//--------------------------------
//Math functions
//--------------------------------
tfxINTERNAL inline float tfx__quake_sqrt(float number) {
	union {
		float f;
		uint32_t i;
	} conv;

	float x2;
	const float threehalfs = 1.5F;

	x2 = number * 0.5F;
	conv.f = number;
	conv.i = 0x5f3759df - (conv.i >> 1);
	conv.f = conv.f * (threehalfs - (x2 * conv.f * conv.f));
	return conv.f;
}
tfxINTERNAL void tfx__make_icospheres();
tfxINTERNAL int tfx__vertex_for_edge(tfx_storage_map_t<int> *point_cache, tfx_vector_t<tfx_vec3_t> *vertices, int first, int second);
tfxINTERNAL void tfx__sub_divide_icosphere(tfx_storage_map_t<int> *point_cache, tfx_vector_t<tfx_vec3_t> *vertices, tfx_vector_t<tfx_face_t> *triangles, tfx_vector_t<tfx_face_t> *result);
tfxINTERNAL int tfx__sort_icosphere_points(void const *left, void const *right);
tfxINTERNAL int tfx__sort_depth(void const *left, void const *right);
tfxINTERNAL void tfx__insertion_sort_depth(tfx_work_queue_t *queue, void *work_entry);
tfxINTERNAL tfx_vec3_t tfx__normalize_vec3(tfx_vec3_t const *v);
tfxINTERNAL tfx_vec3_t tfx__cross_product_vec3(tfx_vec3_t a, tfx_vec3_t b);
tfxINTERNAL float tfx__dot_product_vec3(const tfx_vec3_t *a, const tfx_vec3_t *b) { return (a->x * b->x + a->y * b->y + a->z * b->z); }
tfxINTERNAL inline tfx_vec3_t tfx__normalize_vec3_fast(tfx_vec3_t const *v) { return *v * tfx__quake_sqrt(tfx__dot_product_vec3(v, v)); }
tfxINTERNAL tfxU32 tfx__pack10bit_unsigned(tfx_vec3_t const *v);
tfxINTERNAL tfx_vec3_t tfx__unpack10bit_unsigned(tfxU32 in);
tfxINTERNAL float tfx__gamma_correct(float color, float gamma = tfxGAMMA);
tfxINTERNAL tfx_vec3_t tfx__interpolate_vec3(float tween, tfx_vec3_t from, tfx_vec3_t to);
tfxINTERNAL float tfx__interpolate_float(float tween, float from, float to);

tfxINTERNAL inline tfxWideInt tfx__wide_seedgen_base(tfxWideInt base, tfxWideInt h)
{
	h = tfxWideXOri(base, h);
	tfxWideInt temp = tfxWideShiftRight(h, 15);
	h = tfxWideXOri(h, temp);
	tfxWideInt multiplier1 = tfxWideSetSinglei(0x85ebca6b);
	h = tfxWideMuli(h, multiplier1);
	temp = tfxWideShiftRight(h, 13);
	h = tfxWideXOri(h, temp);
	tfxWideInt multiplier2 = tfxWideSetSinglei(0xc2b2ae35);
	h = tfxWideMuli(h, multiplier2);
	temp = tfxWideShiftRight(h, 16);
	h = tfxWideXOri(h, temp);
	return h;
}

tfxINTERNAL inline tfxWideFloat tfx__wide_seedgen(tfxWideInt h)
{
	h = tfxWideXOri(h, tfxWideShiftRight(h, 15));
	tfxWideInt mult1 = tfxWideSetSinglei(0x85ebca6b);
	h = tfxWideMuli(h, mult1);
	h = tfxWideXOri(h, tfxWideShiftRight(h, 13));
	tfxWideInt mult2 = tfxWideSetSinglei(0xc2b2ae35);
	h = tfxWideMuli(h, mult2);
	h = tfxWideXOri(h, tfxWideShiftRight(h, 16));
	return tfxWideConvert(h);
}

// White-noise scalar in [-1, 1] from a bucket seed and an axis constant (axis decorrelates the
// three components). Pure hash - cheap, no simplex.
tfxINTERNAL inline tfxWideFloat tfx__wide_white_unit(tfxWideInt seed, tfxWideInt axis) {
	return tfxWideMul(tfxWideDiv(tfx__wide_seedgen(tfxWideXOri(seed, axis)), tfxMAXUINTf.m), tfxWideSetSingle(2.f));
}

//Scalar twin of tfx__wide_seedgen's integer half. A murmur3 finalizer, so it is a bijection on 32 bits
//(distinct inputs can never collide) and it avalanches: feed it 0, 1, 2, 3 and the outputs are spread
//across the whole range with no correlation left between them.
tfxINTERNAL inline tfxU32 tfx__seedgen_u32(tfxU32 h) {
	h ^= h >> 15;
	h *= 0x85ebca6b;
	h ^= h >> 13;
	h *= 0xc2b2ae35;
	h ^= h >> 16;
	return h;
}

//Scalar twin of tfx__wide_white_unit, bit for bit: logical shifts, low 32 bits of the multiply and a
//SIGNED convert, matching srli/mullo/cvtepi32_ps. Both must agree exactly or a value drawn at spawn
//cannot be redrawn later in the control loop.
tfxINTERNAL inline float tfx__white_unit(tfxU32 seed, tfxU32 axis) {
	return ((float)(int)tfx__seedgen_u32(seed ^ axis) / (float)UINT32_MAX) * 2.f;
}

//Hash axis the spawn impulse variation is drawn on. Shared by the spawn and by the re-launch in
//tfx_apply_velocity so both land on the same magnitude for a given particle.
#define tfxSPAWN_IMPULSE_HASH_AXIS 0x2545f491
//Hash axis the per particle drag rate is drawn on. Must differ from every other axis or a particle's drag
//would correlate with its launch speed and the two variations would visibly move together.
#define tfxDRAG_VARIATION_HASH_AXIS 0x9e3779b9
//Hash axis a vortex's fluctuation harmonics draw their speeds and phases on
#define tfxVORTEX_FLUCTUATION_HASH_AXIS 0x68e31da4

//A [0, 1) draw, identical on the GPU because 24 bits convert to a float exactly
tfxINTERNAL inline float tfx__hash_unit(tfxU32 seed, tfxU32 axis) {
	return (float)(tfx__seedgen_u32(seed ^ axis) >> 8) * (1.f / 16777216.f);
}

//The axes tfx__generate_gpu_spawn draws each value on, distinct from each other and from the control loop's axes
typedef enum {
	tfxSpawnHashAxis_life = 0x51a70001,
	tfxSpawnHashAxis_random_color,
	tfxSpawnHashAxis_start_frame,
	tfxSpawnHashAxis_width,
	tfxSpawnHashAxis_height,
	tfxSpawnHashAxis_weight,
	tfxSpawnHashAxis_roll_spin,
	tfxSpawnHashAxis_pitch_spin,
	tfxSpawnHashAxis_yaw_spin,
	tfxSpawnHashAxis_pitch_offset,
	tfxSpawnHashAxis_yaw_offset,
	tfxSpawnHashAxis_roll_offset,
	tfxSpawnHashAxis_splatter_z,
	tfxSpawnHashAxis_splatter_phi,
	tfxSpawnHashAxis_splatter_radius,
	tfxSpawnHashAxis_cone_z,
	tfxSpawnHashAxis_cone_phi,
	tfxSpawnHashAxis_noise_x,
	tfxSpawnHashAxis_noise_y,
	tfxSpawnHashAxis_noise_z,
	tfxSpawnHashAxis_shape_side,
	tfxSpawnHashAxis_shape_u,
	tfxSpawnHashAxis_shape_v,
	tfxSpawnHashAxis_shape_w,
	tfxSpawnHashAxis_sequence_theta,		//Drawn from the tick's uid base rather than a particle's uid, so a whole tick's sequence shifts together
	tfxSpawnHashAxis_sequence_phi,
	tfxSpawnHashAxis_sequence_radius,
	tfxSpawnHashAxis_emission_jitter,
	tfxSpawnHashAxis_roll_jitter,
} tfx_spawn_hash_axis;

//--------------------------------
//Control particle inline functions and policies
//--------------------------------
#define tfx__wide_dp_xyz(x1,y1,z1,x2,y2,z2) tfxWideMulAdd(x1, x2, tfxWideMulAdd(y1, y2, tfxWideMul(z1, z2)))

tfxINTERNAL inline void tfx__wide_unpack10bit(tfxWideInt in, tfxWideFloat &x, tfxWideFloat &y, tfxWideFloat &z) {
	const tfxWideInt mask_x = tfxWideSetSinglei(0x3FF00000);
	const tfxWideInt mask_y = tfxWideSetSinglei(0x000FFC00);
	const tfxWideInt mask_z = tfxWideSetSinglei(0x000003FF);
	x = tfxWideConvert(tfxWideShiftRight(tfxWideAndi(in, mask_x), 20));
	y = tfxWideConvert(tfxWideShiftRight(tfxWideAndi(in, mask_y), 10));
	z = tfxWideConvert(tfxWideAndi(in, mask_z));
	x = tfxWideMulAdd(x, one_div_511_wide.m, tfxWIDEMINUSONE.m);
	y = tfxWideMulAdd(y, one_div_511_wide.m, tfxWIDEMINUSONE.m);
	z = tfxWideMulAdd(z, one_div_511_wide.m, tfxWIDEMINUSONE.m);
}

#define tfx__wide_lerp(a, b, t) tfxWideMulAdd(t, tfxWideSub(b, a), a)

//One corner of the value noise lattice. A single hash of the corner's coordinate is unpacked into all
//three vector components, which is what makes this cheap: eight hashes cover the whole 3D vector
//rather than one field having to be sampled three times over.
tfxINTERNAL inline void tfx__wide_value_noise_corner(tfxWideInt lattice_x, tfxWideInt lattice_y, tfxWideInt lattice_z, tfxWideFloat &out_x, tfxWideFloat &out_y, tfxWideFloat &out_z) {
	tfx__wide_unpack10bit(tfx__wide_seedgen_base(tfxWideAddi(lattice_x, lattice_y), lattice_z), out_x, out_y, out_z);
}

tfxINTERNAL inline void tfx__wide_value_noise_3d(tfxWideFloat x, tfxWideFloat y, tfxWideFloat z, tfxWideFloat &out_x, tfxWideFloat &out_y, tfxWideFloat &out_z) {
	const tfxWideFloat floor_x = tfxWideFloor(x);
	const tfxWideFloat floor_y = tfxWideFloor(y);
	const tfxWideFloat floor_z = tfxWideFloor(z);

	const tfxWideFloat three = tfxWideSetSingle(3.f);
	const tfxWideFloat two = tfxWideSetSingle(2.f);
	tfxWideFloat fade_x = tfxWideSub(x, floor_x);
	tfxWideFloat fade_y = tfxWideSub(y, floor_y);
	tfxWideFloat fade_z = tfxWideSub(z, floor_z);
	fade_x = tfxWideMul(tfxWideMul(fade_x, fade_x), tfxWideSub(three, tfxWideMul(two, fade_x)));
	fade_y = tfxWideMul(tfxWideMul(fade_y, fade_y), tfxWideSub(three, tfxWideMul(two, fade_y)));
	fade_z = tfxWideMul(tfxWideMul(fade_z, fade_z), tfxWideSub(three, tfxWideMul(two, fade_z)));

	//Lattice coordinates are premultiplied by large odd constants so that stepping to the far corner
	//of the cell is a single add rather than another multiply. floor_* is already integral, so the
	//truncating convert is exact even for negative positions.
	const tfxWideInt prime_x = tfxWideSetSinglei(1619);
	const tfxWideInt prime_y = tfxWideSetSinglei(31337);
	const tfxWideInt prime_z = tfxWideSetSinglei(6971);
	const tfxWideInt lattice_x0 = tfxWideMuli(tfxWideConverti(floor_x), prime_x);
	const tfxWideInt lattice_y0 = tfxWideMuli(tfxWideConverti(floor_y), prime_y);
	const tfxWideInt lattice_z0 = tfxWideMuli(tfxWideConverti(floor_z), prime_z);
	const tfxWideInt lattice_x1 = tfxWideAddi(lattice_x0, prime_x);
	const tfxWideInt lattice_y1 = tfxWideAddi(lattice_y0, prime_y);
	const tfxWideInt lattice_z1 = tfxWideAddi(lattice_z0, prime_z);

	tfxWideFloat near_x, near_y, near_z, far_x, far_y, far_z;
	tfxWideFloat edge_x, edge_y, edge_z;
	tfxWideFloat slice_x, slice_y, slice_z;

	//z = 0 slice
	tfx__wide_value_noise_corner(lattice_x0, lattice_y0, lattice_z0, near_x, near_y, near_z);
	tfx__wide_value_noise_corner(lattice_x1, lattice_y0, lattice_z0, far_x, far_y, far_z);
	edge_x = tfx__wide_lerp(near_x, far_x, fade_x);
	edge_y = tfx__wide_lerp(near_y, far_y, fade_x);
	edge_z = tfx__wide_lerp(near_z, far_z, fade_x);
	tfx__wide_value_noise_corner(lattice_x0, lattice_y1, lattice_z0, near_x, near_y, near_z);
	tfx__wide_value_noise_corner(lattice_x1, lattice_y1, lattice_z0, far_x, far_y, far_z);
	slice_x = tfx__wide_lerp(edge_x, tfx__wide_lerp(near_x, far_x, fade_x), fade_y);
	slice_y = tfx__wide_lerp(edge_y, tfx__wide_lerp(near_y, far_y, fade_x), fade_y);
	slice_z = tfx__wide_lerp(edge_z, tfx__wide_lerp(near_z, far_z, fade_x), fade_y);

	//z = 1 slice, blended straight into the output
	tfx__wide_value_noise_corner(lattice_x0, lattice_y0, lattice_z1, near_x, near_y, near_z);
	tfx__wide_value_noise_corner(lattice_x1, lattice_y0, lattice_z1, far_x, far_y, far_z);
	edge_x = tfx__wide_lerp(near_x, far_x, fade_x);
	edge_y = tfx__wide_lerp(near_y, far_y, fade_x);
	edge_z = tfx__wide_lerp(near_z, far_z, fade_x);
	tfx__wide_value_noise_corner(lattice_x0, lattice_y1, lattice_z1, near_x, near_y, near_z);
	tfx__wide_value_noise_corner(lattice_x1, lattice_y1, lattice_z1, far_x, far_y, far_z);
	out_x = tfx__wide_lerp(slice_x, tfx__wide_lerp(edge_x, tfx__wide_lerp(near_x, far_x, fade_x), fade_y), fade_z);
	out_y = tfx__wide_lerp(slice_y, tfx__wide_lerp(edge_y, tfx__wide_lerp(near_y, far_y, fade_x), fade_y), fade_z);
	out_z = tfx__wide_lerp(slice_z, tfx__wide_lerp(edge_z, tfx__wide_lerp(near_z, far_z, fade_x), fade_y), fade_z);
}

//Each corner of the simplex cell around a sample point: its offset to the point and its lattice hash
struct tfx_wide_simplex_cell_t {
	tfxWideFloat x[4];
	tfxWideFloat y[4];
	tfxWideFloat z[4];
	tfxWideInt hash[4];
};

//The lattice is premultiplied by the value noise primes and hashed the same way, so there is no permutation
//table to gather from lane by lane.
tfxINTERNAL inline void tfx__wide_simplex_cell(tfxWideFloat x, tfxWideFloat y, tfxWideFloat z, tfx_wide_simplex_cell_t &cell) {
	const tfxWideFloat skew = tfxWideMul(tfxWideAdd(x, tfxWideAdd(y, z)), tfxWideSetSingle(1.f / 3.f));
	const tfxWideFloat cell_x = tfxWideFloor(tfxWideAdd(x, skew));
	const tfxWideFloat cell_y = tfxWideFloor(tfxWideAdd(y, skew));
	const tfxWideFloat cell_z = tfxWideFloor(tfxWideAdd(z, skew));
	const tfxWideFloat unskew = tfxWideMul(tfxWideAdd(tfxWideAdd(cell_x, cell_y), cell_z), tfxWideSetSingle(1.f / 6.f));
	const tfxWideFloat x0 = tfxWideSub(x, tfxWideSub(cell_x, unskew));
	const tfxWideFloat y0 = tfxWideSub(y, tfxWideSub(cell_y, unskew));
	const tfxWideFloat z0 = tfxWideSub(z, tfxWideSub(cell_z, unskew));

	//Which of the six tetrahedra the point is in decides the order the middle two corners step along the axes
	const tfxWideFloat all_bits = tfxWideCast(tfxWideSetSinglei(-1));
	const tfxWideFloat x_ge_y = tfxWideGreaterEqual(x0, y0);
	const tfxWideFloat y_ge_z = tfxWideGreaterEqual(y0, z0);
	const tfxWideFloat x_ge_z = tfxWideGreaterEqual(x0, z0);
	const tfxWideFloat x_lt_y = tfxWideXOr(x_ge_y, all_bits);
	const tfxWideFloat first_step_x = tfxWideAnd(x_ge_y, x_ge_z);
	const tfxWideFloat first_step_y = tfxWideAnd(x_lt_y, y_ge_z);
	const tfxWideFloat first_step_z = tfxWideXOr(tfxWideOr(x_ge_z, y_ge_z), all_bits);
	const tfxWideFloat second_step_x = tfxWideOr(x_ge_y, x_ge_z);
	const tfxWideFloat second_step_y = tfxWideOr(x_lt_y, y_ge_z);
	const tfxWideFloat second_step_z = tfxWideXOr(tfxWideAnd(y_ge_z, x_ge_z), all_bits);

	const tfxWideFloat one = tfxWideSetSingle(1.f);
	const tfxWideFloat one_sixth = tfxWideSetSingle(1.f / 6.f);
	const tfxWideFloat one_third = tfxWideSetSingle(1.f / 3.f);
	const tfxWideFloat half = tfxWideSetSingle(0.5f);
	cell.x[0] = x0;
	cell.y[0] = y0;
	cell.z[0] = z0;
	cell.x[1] = tfxWideAdd(tfxWideSub(x0, tfxWideAnd(first_step_x, one)), one_sixth);
	cell.y[1] = tfxWideAdd(tfxWideSub(y0, tfxWideAnd(first_step_y, one)), one_sixth);
	cell.z[1] = tfxWideAdd(tfxWideSub(z0, tfxWideAnd(first_step_z, one)), one_sixth);
	cell.x[2] = tfxWideAdd(tfxWideSub(x0, tfxWideAnd(second_step_x, one)), one_third);
	cell.y[2] = tfxWideAdd(tfxWideSub(y0, tfxWideAnd(second_step_y, one)), one_third);
	cell.z[2] = tfxWideAdd(tfxWideSub(z0, tfxWideAnd(second_step_z, one)), one_third);
	cell.x[3] = tfxWideSub(x0, half);
	cell.y[3] = tfxWideSub(y0, half);
	cell.z[3] = tfxWideSub(z0, half);

	//floor() is already integral, so the truncating convert is exact for negative cells too
	const tfxWideInt prime_x = tfxWideSetSinglei(1619);
	const tfxWideInt prime_y = tfxWideSetSinglei(31337);
	const tfxWideInt prime_z = tfxWideSetSinglei(6971);
	const tfxWideInt lattice_x = tfxWideMuli(tfxWideConverti(cell_x), prime_x);
	const tfxWideInt lattice_y = tfxWideMuli(tfxWideConverti(cell_y), prime_y);
	const tfxWideInt lattice_z = tfxWideMuli(tfxWideConverti(cell_z), prime_z);
	cell.hash[0] = tfx__wide_seedgen_base(tfxWideAddi(lattice_x, lattice_y), lattice_z);
	cell.hash[1] = tfx__wide_seedgen_base(tfxWideAddi(tfxWideAddi(lattice_x, tfxWideAndi(tfxWideCasti(first_step_x), prime_x)), tfxWideAddi(lattice_y, tfxWideAndi(tfxWideCasti(first_step_y), prime_y))), tfxWideAddi(lattice_z, tfxWideAndi(tfxWideCasti(first_step_z), prime_z)));
	cell.hash[2] = tfx__wide_seedgen_base(tfxWideAddi(tfxWideAddi(lattice_x, tfxWideAndi(tfxWideCasti(second_step_x), prime_x)), tfxWideAddi(lattice_y, tfxWideAndi(tfxWideCasti(second_step_y), prime_y))), tfxWideAddi(lattice_z, tfxWideAndi(tfxWideCasti(second_step_z), prime_z)));
	cell.hash[3] = tfx__wide_seedgen_base(tfxWideAddi(tfxWideAddi(lattice_x, prime_x), tfxWideAddi(lattice_y, prime_y)), tfxWideAddi(lattice_z, prime_z));
}

//0.5 rather than Gustavson's 0.6: at 0.6 a corner's kernel is still non zero where the point leaves its cell, so the field jumps there
#define tfxSIMPLEX_KERNEL_RADIUS_SQUARED 0.5f

tfxINTERNAL inline tfxWideFloat tfx__wide_simplex_falloff(tfxWideFloat x, tfxWideFloat y, tfxWideFloat z) {
	tfxWideFloat falloff = tfxWideSub(tfxWideSub(tfxWideSub(tfxWideSetSingle(tfxSIMPLEX_KERNEL_RADIUS_SQUARED), tfxWideMul(x, x)), tfxWideMul(y, y)), tfxWideMul(z, z));
	return tfxWideMax(falloff, tfxWideSetZero);
}

//Perlin's 12 edge gradient dotted with the corner offset. The low 4 hash bits pick the two axes and their signs.
tfxINTERNAL inline tfxWideFloat tfx__wide_simplex_corner_dot(tfxWideInt hash, tfxWideFloat x, tfxWideFloat y, tfxWideFloat z) {
	const tfxWideInt zero = tfxWideSetZeroi;
	const tfxWideFloat u_is_x = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(8)), zero));
	const tfxWideFloat v_is_y = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(12)), zero));
	const tfxWideFloat v_is_x = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(13)), tfxWideSetSinglei(12)));
	const tfxWideFloat u = tfxWideBlendv(y, x, u_is_x);
	const tfxWideFloat v = tfxWideBlendv(tfxWideBlendv(z, x, v_is_x), y, v_is_y);
	const tfxWideFloat u_sign = tfxWideCast(tfxWideShiftLeft(hash, 31));
	const tfxWideFloat v_sign = tfxWideCast(tfxWideShiftLeft(tfxWideAndi(hash, tfxWideSetSinglei(2)), 30));
	return tfxWideAdd(tfxWideXOr(u, u_sign), tfxWideXOr(v, v_sign));
}

//The same edge as tfx__wide_simplex_corner_dot, as a vector
tfxINTERNAL inline void tfx__wide_simplex_corner_edge(tfxWideInt hash, tfxWideFloat &edge_x, tfxWideFloat &edge_y, tfxWideFloat &edge_z) {
	const tfxWideInt zero = tfxWideSetZeroi;
	const tfxWideFloat all_bits = tfxWideCast(tfxWideSetSinglei(-1));
	const tfxWideFloat one = tfxWideSetSingle(1.f);
	const tfxWideFloat u_is_x = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(8)), zero));
	const tfxWideFloat v_is_y = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(12)), zero));
	const tfxWideFloat v_is_x = tfxWideCast(tfxWideEqualsi(tfxWideAndi(hash, tfxWideSetSinglei(13)), tfxWideSetSinglei(12)));
	const tfxWideFloat u_is_y = tfxWideXOr(u_is_x, all_bits);
	const tfxWideFloat v_is_z = tfxWideXOr(tfxWideOr(v_is_y, v_is_x), all_bits);
	const tfxWideFloat u_signed_one = tfxWideXOr(one, tfxWideCast(tfxWideShiftLeft(hash, 31)));
	const tfxWideFloat v_signed_one = tfxWideXOr(one, tfxWideCast(tfxWideShiftLeft(tfxWideAndi(hash, tfxWideSetSinglei(2)), 30)));
	edge_x = tfxWideOr(tfxWideAnd(u_is_x, u_signed_one), tfxWideAnd(v_is_x, v_signed_one));
	edge_y = tfxWideOr(tfxWideAnd(u_is_y, u_signed_one), tfxWideAnd(v_is_y, v_signed_one));
	edge_z = tfxWideAnd(v_is_z, v_signed_one);
}

tfxINTERNAL inline tfxWideFloat tfx__wide_simplex_corner(tfxWideInt hash, tfxWideFloat x, tfxWideFloat y, tfxWideFloat z) {
	tfxWideFloat falloff = tfx__wide_simplex_falloff(x, y, z);
	falloff = tfxWideMul(falloff, falloff);
	falloff = tfxWideMul(falloff, falloff);
	return tfxWideMul(falloff, tfx__wide_simplex_corner_dot(hash, x, y, z));
}

//Accumulates d/dp of falloff^4 * dot(edge, offset), which is falloff^4 * edge - 8 * falloff^3 * dot * offset
tfxINTERNAL inline void tfx__wide_simplex_corner_gradient(tfxWideInt hash, tfxWideFloat x, tfxWideFloat y, tfxWideFloat z, tfxWideFloat &gradient_x, tfxWideFloat &gradient_y, tfxWideFloat &gradient_z) {
	tfxWideFloat edge_x, edge_y, edge_z;
	tfx__wide_simplex_corner_edge(hash, edge_x, edge_y, edge_z);
	const tfxWideFloat falloff = tfx__wide_simplex_falloff(x, y, z);
	const tfxWideFloat falloff_squared = tfxWideMul(falloff, falloff);
	const tfxWideFloat falloff_fourth = tfxWideMul(falloff_squared, falloff_squared);
	const tfxWideFloat dot = tfxWideMulAdd(edge_x, x, tfxWideMulAdd(edge_y, y, tfxWideMul(edge_z, z)));
	const tfxWideFloat offset_scale = tfxWideMul(tfxWideMul(tfxWideSetSingle(-8.f), tfxWideMul(falloff_squared, falloff)), dot);
	gradient_x = tfxWideAdd(gradient_x, tfxWideMulAdd(falloff_fourth, edge_x, tfxWideMul(offset_scale, x)));
	gradient_y = tfxWideAdd(gradient_y, tfxWideMulAdd(falloff_fourth, edge_y, tfxWideMul(offset_scale, y)));
	gradient_z = tfxWideAdd(gradient_z, tfxWideMulAdd(falloff_fourth, edge_z, tfxWideMul(offset_scale, z)));
}

tfxINTERNAL inline tfxWideFloat tfx__wide_simplex_noise_3d(tfxWideFloat x, tfxWideFloat y, tfxWideFloat z) {
	tfx_wide_simplex_cell_t cell;
	tfx__wide_simplex_cell(x, y, z, cell);
	tfxWideFloat sum = tfx__wide_simplex_corner(cell.hash[0], cell.x[0], cell.y[0], cell.z[0]);
	sum = tfxWideAdd(sum, tfx__wide_simplex_corner(cell.hash[1], cell.x[1], cell.y[1], cell.z[1]));
	sum = tfxWideAdd(sum, tfx__wide_simplex_corner(cell.hash[2], cell.x[2], cell.y[2], cell.z[2]));
	sum = tfxWideAdd(sum, tfx__wide_simplex_corner(cell.hash[3], cell.x[3], cell.y[3], cell.z[3]));
	return tfxWideMul(sum, tfxWideSetSingle(32.f));
}

//Gradient of tfx__wide_simplex_noise_3d without its final scale of 32, which callers fold into their own
tfxINTERNAL inline void tfx__wide_simplex_noise_3d_gradient(tfxWideFloat x, tfxWideFloat y, tfxWideFloat z, tfxWideFloat &gradient_x, tfxWideFloat &gradient_y, tfxWideFloat &gradient_z) {
	tfx_wide_simplex_cell_t cell;
	tfx__wide_simplex_cell(x, y, z, cell);
	gradient_x = tfxWideSetZero;
	gradient_y = tfxWideSetZero;
	gradient_z = tfxWideSetZero;
	tfx__wide_simplex_corner_gradient(cell.hash[0], cell.x[0], cell.y[0], cell.z[0], gradient_x, gradient_y, gradient_z);
	tfx__wide_simplex_corner_gradient(cell.hash[1], cell.x[1], cell.y[1], cell.z[1], gradient_x, gradient_y, gradient_z);
	tfx__wide_simplex_corner_gradient(cell.hash[2], cell.x[2], cell.y[2], cell.z[2], gradient_x, gradient_y, gradient_z);
	tfx__wide_simplex_corner_gradient(cell.hash[3], cell.x[3], cell.y[3], cell.z[3], gradient_x, gradient_y, gradient_z);
}

tfxINTERNAL inline void tfx__wide_unpack16bit(tfxWideInt xy, tfxWideInt zw, tfxWideFloat &x, tfxWideFloat &y, tfxWideFloat &z, tfxWideFloat &w) {
	const tfxWideInt mask_ffff = tfxWideSetSinglei(0xFFFF);
	const tfxWideInt sign_bit = tfxWideSetSinglei(0x8000);

	// Extract and sign-extend x (low 16 bits of xy)
	tfxWideInt x_val = tfxWideAndi(xy, mask_ffff);
	tfxWideInt x_sign = tfxWideShiftRight(tfxWideAndi(x_val, sign_bit), 15);
	x_val = tfxWideSubi(x_val, tfxWideShiftLeft(x_sign, 16));

	// Extract and sign-extend y (high 16 bits of xy)
	tfxWideInt y_val = tfxWideShiftRight(xy, 16);
	tfxWideInt y_sign = tfxWideShiftRight(tfxWideAndi(y_val, sign_bit), 15);
	y_val = tfxWideSubi(y_val, tfxWideShiftLeft(y_sign, 16));

	// Extract and sign-extend z (low 16 bits of zw)
	tfxWideInt z_val = tfxWideAndi(zw, mask_ffff);
	tfxWideInt z_sign = tfxWideShiftRight(tfxWideAndi(z_val, sign_bit), 15);
	z_val = tfxWideSubi(z_val, tfxWideShiftLeft(z_sign, 16));

	// Extract and sign-extend w (high 16 bits of zw)
	tfxWideInt w_val = tfxWideShiftRight(zw, 16);
	tfxWideInt w_sign = tfxWideShiftRight(tfxWideAndi(w_val, sign_bit), 15);
	w_val = tfxWideSubi(w_val, tfxWideShiftLeft(w_sign, 16));

	x = tfxWideMul(tfxWideConvert(x_val), one_div_32767_wide.m);
	y = tfxWideMul(tfxWideConvert(y_val), one_div_32767_wide.m);
	z = tfxWideMul(tfxWideConvert(z_val), one_div_32767_wide.m);
	w = tfxWideMul(tfxWideConvert(w_val), one_div_32767_wide.m);
}


tfxINTERNAL inline void tfx__wide_transform_packed_quaternion_vec3(tfxWideInt *quaternion_xy, tfxWideInt *quaternion_zw, tfxWideFloat *x, tfxWideFloat *y, tfxWideFloat *z) {
	tfxWideFloat q_x, q_y, q_z, q_w;
	tfx__wide_unpack16bit(*quaternion_xy, *quaternion_zw, q_x, q_y, q_z, q_w);

	tfxWideFloat c_x = tfxWideAdd(tfxWideSub(tfxWideMul(*y, q_z), tfxWideMul(*z, q_y)), tfxWideMul(*x, q_w));
	tfxWideFloat c_y = tfxWideAdd(tfxWideSub(tfxWideMul(*z, q_x), tfxWideMul(*x, q_z)), tfxWideMul(*y, q_w));
	tfxWideFloat c_z = tfxWideAdd(tfxWideSub(tfxWideMul(*x, q_y), tfxWideMul(*y, q_x)), tfxWideMul(*z, q_w));

	*x = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_y, q_z), tfxWideMul(c_z, q_y)), tfxWIDETWO.m), *x);
	*y = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_z, q_x), tfxWideMul(c_x, q_z)), tfxWIDETWO.m), *y);
	*z = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_x, q_y), tfxWideMul(c_y, q_x)), tfxWIDETWO.m), *z);
}


tfxINTERNAL inline tfxWideInt tfx__wide_pack16bit_2sscaled(tfxWideFloat v_x, tfxWideFloat v_y, tfxWideFloat max_value) {
	const tfxWideInt bits16 = tfxWideSetSinglei(0xFFFF);
	tfxWideInt converted_y = tfxWideConverti(tfxWideMul(v_y, max_value));
	converted_y = tfxWideAndi(converted_y, bits16);
	converted_y = tfxWideShiftLeft(converted_y, 16);
	tfxWideInt converted_x = tfxWideConverti(tfxWideMul(v_x, max_value));
	converted_x = tfxWideAndi(converted_x, bits16);
	return tfxWideOri(converted_x, converted_y);
}

tfxINTERNAL inline void tfx__wide_cross_product(tfxWideFloat ax, tfxWideFloat ay, tfxWideFloat az, tfxWideFloat *bx, tfxWideFloat *by, tfxWideFloat *bz, tfxWideFloat *rx, tfxWideFloat *ry, tfxWideFloat *rz) {
	*rx = tfxWideSub(tfxWideMul(ay, *bz), tfxWideMul(az, *by));
	*ry = tfxWideSub(tfxWideMul(az, *bx), tfxWideMul(ax, *bz));
	*rz = tfxWideSub(tfxWideMul(ax, *by), tfxWideMul(ay, *bx));
}


tfxINTERNAL inline tfxWideFloat tfx__wide_bezier_sampler(tfxWideFloat t, tfxWideFloat node1, tfxWideFloat curve1, tfxWideFloat curve2, tfxWideFloat node2) {
	tfxWideFloat u = tfxWideSub(tfxWIDEONE.m, t);
	tfxWideFloat w1 = tfxWideMul(tfxWideMul(u, u), u);
	tfxWideFloat w2 = tfxWideMul(tfxWideMul(tfxWideMul(tfxWIDETHREE.m, u), u), t);
	tfxWideFloat w3 = tfxWideMul(tfxWideMul(tfxWideMul(tfxWIDETHREE.m, u), t), t);
	tfxWideFloat w4 = tfxWideMul(tfxWideMul(t, t), t);
	return tfxWideAdd(tfxWideAdd(tfxWideAdd(tfxWideMul(w1, node1), tfxWideMul(w2, curve1)), tfxWideMul(w3, curve2)), tfxWideMul(w4, node2));
}

tfxINTERNAL inline tfxWideFloat tfx__wide_linear_sampler(tfxWideFloat from, tfxWideFloat to, tfxWideFloat t) {
	return tfxWideAdd(from, tfxWideMul(tfxWideSub(to, from), t));
}

tfxINTERNAL inline tfxWideInt tfx__wide_pack8bit_xyz(tfxWideFloat const &v_x, tfxWideFloat const &v_y, tfxWideFloat const &v_z) {
	const tfxWideFloat w127 = tfxWideSetSingle(127.f);
	const tfxWideInt bits8 = tfxWideSetSinglei(0xFF);
	tfxWideInt converted_x = tfxWideConverti(tfxWideMul(v_x, w127));
	converted_x = tfxWideAndi(converted_x, bits8);
	tfxWideInt converted_y = tfxWideConverti(tfxWideMul(v_y, w127));
	converted_y = tfxWideAndi(converted_y, bits8);
	converted_y = tfxWideShiftLeft(converted_y, 8);
	tfxWideInt converted_z = tfxWideConverti(tfxWideMul(v_z, w127));
	converted_z = tfxWideAndi(converted_z, bits8);
	converted_z = tfxWideShiftLeft(converted_z, 16);
	return tfxWideOri(tfxWideOri(converted_x, converted_y), converted_z);
}

//The effect hue in the low 16 bits of tfx_gpu_particle_dispatch_t::property_index: turns wrapped to +-0.5 as snorm16
tfxINTERNAL inline tfxU32 tfx__pack_hue16(float hue_turns) {
	const float wrapped_turns = hue_turns - floorf(hue_turns + 0.5f);
	return (tfxU32)(int)floorf(wrapped_turns * 65534.f + 0.5f) & 0xFFFF;
}

//The hue byte of tfx_instance_t::alignment: turns wrapped to +-0.5 as snorm8 in bits 24-31
tfxINTERNAL inline tfxWideInt tfx__wide_pack_hue8(tfxWideFloat hue_turns) {
	const tfxWideFloat wrapped_turns = tfxWideSub(hue_turns, tfxWideFloor(tfxWideAdd(hue_turns, tfxWIDEHALF.m)));
	const tfxWideInt snorm = tfxWideConverti(tfxWideFloor(tfxWideAdd(tfxWideMul(wrapped_turns, tfxWideSetSingle(254.f)), tfxWIDEHALF.m)));
	return tfxWideShiftLeft(tfxWideAndi(snorm, tfxWideSetSinglei(0xFF)), 24);
}


tfxINTERNAL inline float tfx__length_vec3_nosqr(tfx_vec3_t const *v) {
	return v->x * v->x + v->y * v->y + v->z * v->z;
}

tfxINTERNAL inline tfxU64 tfx__pack16bit4_snorm(float x, float y, float z, float w) {
    union
    {
        signed short in[4];
        tfxU64 out;
    } u;

    x = x * 32767.f;
    y = y * 32767.f;
    z = z * 32767.f;
    w = w * 32767.f;

    u.in[0] = (signed short)x;
    u.in[1] = (signed short)y;
    u.in[2] = (signed short)z;
    u.in[3] = (signed short)w;

    return u.out;
}


//Takes an authored force vector into whatever space the particle bank is in. Two independent steps: the authored
//space says what the vector means, and relative_position says what space the particles are in, so taking it to world
//in between is what lets the two be chosen separately.
tfxINTERNAL inline tfx_vec3_t tfx__resolve_force_direction(tfx_vec3_t direction, tfx_force_space space, tfx_particle_emitter_state_t *emitter, tfx_effect_state_t *parent_effect, tfx_quaternion_t *inverse_emitter_rotation, bool to_local_space) {
	switch (space) {
	case tfxForceSpaceEffect:
		direction = tfx__rotate_vector_quaternion(&parent_effect->rotation, direction);
		break;
	case tfxForceSpaceEmitter:
		direction = tfx__rotate_vector_quaternion(&emitter->rotation, direction);
		break;
	case tfxForceSpaceWorld:
		break;
	}
	if (to_local_space) {
		direction = tfx__rotate_vector_quaternion(inverse_emitter_rotation, direction);
	}
	return direction;
}

//The affine twin of tfx__resolve_force_direction: a point needs the translation as well as the rotation, which is the
//whole reason the position dependent types are more work than wind.
tfxINTERNAL inline tfx_vec3_t tfx__get_force_origin(const tfx_force_t *force, tfx_particle_emitter_state_t *emitter, tfx_effect_state_t *parent_effect, tfx_quaternion_t *inverse_emitter_rotation, bool to_local_space, float overall_scale) {
	tfx_vec3_t origin = force->origin;
	//An Effect or Emitter space origin is an offset in authored units, so it scales on the way out the same way a
	//spawn position does. A World space origin is an absolute point and scales with nothing.
	switch (force->space) {
	case tfxForceSpaceEffect:
		origin = tfx__rotate_vector_quaternion(&parent_effect->rotation, origin);
		origin.x = origin.x * overall_scale + parent_effect->world_position.x;
		origin.y = origin.y * overall_scale + parent_effect->world_position.y;
		origin.z = origin.z * overall_scale + parent_effect->world_position.z;
		break;
	case tfxForceSpaceEmitter:
		origin = tfx__rotate_vector_quaternion(&emitter->rotation, origin);
		origin.x = origin.x * overall_scale + emitter->world_position.x;
		origin.y = origin.y * overall_scale + emitter->world_position.y;
		origin.z = origin.z * overall_scale + emitter->world_position.z;
		break;
	case tfxForceSpaceWorld:
		break;
	}
	if (to_local_space) {
		//Exact inverse of the relative branch of tfx__transform_particle_captured_position:
		//world = rotation * (bank + handle) * overall_scale + world_position. So the bank is in unscaled authored
		//units and does not carry the handle - which is why this divides rather than multiplies, and subtracts the
		//handle rather than adding it.
		float inverse_scale = overall_scale > 0.f ? 1.f / overall_scale : 0.f;
		origin.x -= emitter->world_position.x;
		origin.y -= emitter->world_position.y;
		origin.z -= emitter->world_position.z;
		origin = tfx__rotate_vector_quaternion(inverse_emitter_rotation, origin);
		origin.x = origin.x * inverse_scale - emitter->handle.x;
		origin.y = origin.y * inverse_scale - emitter->handle.y;
		origin.z = origin.z * inverse_scale - emitter->handle.z;
	}
	return origin;
}

typedef tfxWideFloat(*tfx_wide_easing_function)(tfxWideFloat);

//Section: Control_Position_Policies
/*
I've gone through many iterations over how to organise the functions that update a particle's position. I went from a single function which became problematic
after introducing other features like noise, paths and such and having a single function with if statements was too large and unwieldy. Then I separated out into 
different functions which repeated a lot of code, this was harder to maintain. Then I put that repeated code into macros which was just ugly and hard to debug.
Then I switched those to inline functions which was a little better but adding yet more features made the whole process a bit of a mess. Finally I settled on template
policies. I'm not a huge fan of templates but in this case they seem to work very well and allows me to avoid repeated code and let the compiler produce all of
the different variations of the control functions that I need based on the polices I use in the templated function.

There are 2 templated functions that are run, one which sets up variables outside of the particle loop, and the other applies the policies inside the loop. So for
example the templated function would be called like this:

//Setup necessary variables outside of the loop:
tfx__setup_particles_position<
	tfx_setup_vecolity_lookup_policy, 
	tfx_setup_weight_lookup_policy
>(work_entry, ctx);

//Perform the following opperations on particles inside the loop:
tfx__update_particles_position<
	tfx_apply_life_based_on_age,
	tfx_apply_lookup_velocity,
	tfx_apply_lookup_weight,
	tfx_apply_velocity,
	tfx_apply_load_position,
	tfx_apply_position
>(work_entry, ctx);

In order to pass around variables between the different policy functions this context struct is used. Not all of these variables are used in every situation
of course.
*/
struct tfx_position_policy_context {
	tfxWideArray position_x, position_y, position_z;
	tfxWideFloat velocity_x, velocity_y, velocity_z;
	//The velocity of the medium the particle is suspended in - the "air". Noise, motion randomness
	//and the force list all sum into this one accumulator.
	tfxWideFloat medium_velocity_x, medium_velocity_y, medium_velocity_z;
	//The anisotropic split of the medium velocity against the direction of travel, pre-baked into the
	//two coefficients the inner loop actually multiplies by so it never has to subtract.
	tfxWideFloat noise_swerve_gain_minus_one, noise_speed_gain_minus_swerve_gain;
	tfxWideFloat weight;
	tfxWideFloat velocity;
	//Fraction of the current velocity that drag removes this frame, and the number of seconds of
	//acceleration that survives it. Both come out of the same exact integration of
	//dv/dt = acceleration - drag_rate * velocity, see tfx_setup_vecolity_lookup_policy.
	tfxWideFloat drag_alpha;
	tfxWideFloat acceleration_scale;
	//How much each coefficient moves between the emitter's drag rate and that rate plus drag_variation.
	//Both endpoints are integrated exactly at setup and the per particle draw lerps between them.
	tfxWideFloat drag_alpha_variation;
	tfxWideFloat acceleration_scale_variation;
	tfxWideFloat drag_alpha_age_scale;
	tfxWideFloat spawn_impulse;
	tfxWideFloat spawn_impulse_variation;
	tfxWideFloat life;
	tfxWideFloat velocity_adjuster;
	tfxWideFloat overall_scale_wide;
	tfxWideFloat lookup_velocity;
	tfxWideFloat lookup_weight;
	tfxWideFloat lookup_velocity_turbulance;
	tfxWideFloat lookup_noise_resolution;
	tfxWideFloat node_count;
	tfxWideFloat global_noise;
	tfxWideFloat emitter_width, emitter_height, emitter_depth;
	tfxWideFloat emitter_offset_x, emitter_offset_y, emitter_offset_z;
	tfxWideFloat path_position;
	tfxWideFloat path_offset;
	tfxWideFloat path_scale_variation;
	tfxWideFloat motion_randomness_base;
	//Frame length relative to a 60fps frame, used to make the motion randomness speed walk
	//accumulate per unit of time rather than per frame. 1.0 at 60fps.
	tfxWideInt capture_after_transform;
	tfx_vector_align_type vector_align_type;
	tfx_emission_type emission_type;
	tfx_control_work_entry_t *work_entry;
	tfx_instance_t *sprites;
	tfxU32 running_sprite_index;
	tfxU32 start_diff;
	tfxWideInt capture_after_transform_flag;
	tfx_particle_emitter_state_t *emitter;
	tfx_emitter_path_t *path;
	tfx_graph_t *velocity_graph;
	tfx_graph_t *weight_graph;
	tfx_graph_t *velocity_turbulance_graph;
	tfx_graph_t *noise_resolution_graph;
	tfx_graph_t *motion_randomness_graph;
	tfx_wide_easing_function velocity_easing;
	tfx_wide_easing_function weight_easing;
	tfx_wide_easing_function velocity_turbulance_easing;
	tfx_wide_easing_function noise_resolution_easing;
	tfx_wide_easing_function motion_randomness_easing;
	tfxWideFloat force_medium_x, force_medium_y, force_medium_z;
	tfxContextPolicyFlags flags;
	tfx_location_fluctuation_t location_fluctuations[tfxMAX_FORCES];	//Indexed like work_entry->resolved_forces
	tfx_user_spawn_locations_t *global_relative_locations;				//Non-null when a relative bank transforms global forces through user spawn locations
	tfx_vec3_t global_relative_handle;
};

//Control setup policies
//These policy structs are run outside of the loop to set up things like graph access and emitter position etc.
struct tfx_setup_vecolity_lookup_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_weight_lookup_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_path_life_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_forces_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_path_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_line_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

struct tfx_setup_transform_policy {
	static void apply(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);
};

//Control loop policies
//These policy structs are run inside the particle loop. They should all be inlined at compile time to build the different function
//variations based on the control profile of the emitter.
struct tfx_apply_load_life {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.life = tfxWideLoad(&bank.life[index]);
	}
};

struct tfx_apply_life_based_on_path {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideFloat path_position = tfxWideLoad(&bank.path_position[index]);
		ctx.life = tfxWideDiv(path_position, ctx.node_count);
	}
};

struct tfx_apply_lookup_velocity {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		const tfxWideFloat base_velocity = tfxWideLoad(&bank.base_velocity[index]);
		tfxWideFloat velocity_time = ctx.velocity_easing(ctx.life);
		ctx.lookup_velocity = (ctx.flags & tfx_ctx_policy_flag_velocity_is_bezier_graph) ?
			tfx__wide_bezier_sampler(velocity_time, ctx.velocity_graph->wide_graph.from, ctx.velocity_graph->wide_graph.curve1, ctx.velocity_graph->wide_graph.curve2, ctx.velocity_graph->wide_graph.to) :
			tfx__wide_linear_sampler(ctx.velocity_graph->wide_graph.from, ctx.velocity_graph->wide_graph.to, velocity_time);
		if (ctx.flags & tfx_ctx_policy_flag_velocity_has_oscillator) {
			ctx.lookup_velocity = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_velocity, velocity_time, ctx.velocity_graph->wide_oscillator);
		}
		ctx.velocity = tfxWideMul(ctx.lookup_velocity, base_velocity);
	}
};

struct tfx_apply_lookup_weight {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		const tfxWideFloat base_weight = tfxWideLoad(&bank.base_weight[index]);
		tfxWideFloat weight_time = ctx.weight_easing(ctx.life);
		ctx.lookup_weight = (ctx.flags & tfx_ctx_policy_flag_weight_is_bezier_graph) ? 
			tfx__wide_bezier_sampler(weight_time, ctx.weight_graph->wide_graph.from, ctx.weight_graph->wide_graph.curve1, ctx.weight_graph->wide_graph.curve2, ctx.weight_graph->wide_graph.to) :
			tfx__wide_linear_sampler(ctx.weight_graph->wide_graph.from, ctx.weight_graph->wide_graph.to, weight_time);
		if (ctx.flags & tfx_ctx_policy_flag_weight_has_oscillator) {
			ctx.lookup_weight = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_weight, weight_time, ctx.weight_graph->wide_oscillator);
		}
		ctx.weight = tfxWideMul(ctx.lookup_weight, base_weight);
	}
};

//	travel_direction = particle_velocity / |particle_velocity|
//	along_travel     = (medium_velocity . travel_direction) * travel_direction   changes speed only
//	across_travel    = medium_velocity - along_travel                            changes direction only
//	medium_velocity  = speed_gain * along_travel + swerve_gain * across_travel
tfxINTERNAL inline void tfx__wide_split_medium_velocity(tfx_position_policy_context &ctx, tfxWideFloat travel_x, tfxWideFloat travel_y, tfxWideFloat travel_z, tfxWideFloat &medium_x, tfxWideFloat &medium_y, tfxWideFloat &medium_z) {
	tfxWideFloat length_squared = tfxWideMul(travel_x, travel_x);
	length_squared = tfxWideMulAdd(travel_y, travel_y, length_squared);
	length_squared = tfxWideMulAdd(travel_z, travel_z, length_squared);
	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON8.m));
	travel_x = tfxWideMul(travel_x, inverse_length);
	travel_y = tfxWideMul(travel_y, inverse_length);
	travel_z = tfxWideMul(travel_z, inverse_length);

	const tfxWideFloat movement_fade = tfxWideMul(length_squared, tfxWideMul(inverse_length, inverse_length));
	const tfxWideFloat swerve_gain = tfxWideMulAdd(movement_fade, ctx.noise_swerve_gain_minus_one, tfxWIDEONE.m);

	tfxWideFloat along_travel = tfxWideMul(medium_x, travel_x);
	along_travel = tfxWideMulAdd(medium_y, travel_y, along_travel);
	along_travel = tfxWideMulAdd(medium_z, travel_z, along_travel);
	const tfxWideFloat along_scale = tfxWideMul(along_travel, tfxWideMul(movement_fade, ctx.noise_speed_gain_minus_swerve_gain));

	medium_x = tfxWideMulAdd(along_scale, travel_x, tfxWideMul(swerve_gain, medium_x));
	medium_y = tfxWideMulAdd(along_scale, travel_y, tfxWideMul(swerve_gain, medium_y));
	medium_z = tfxWideMulAdd(along_scale, travel_z, tfxWideMul(swerve_gain, medium_z));
}

//Samples a force's profile graph at a distance already expressed as a fraction of the field's extent. Values at or
//past the far edge are killed outright rather than clamped: clamping would leave the graph's end value acting at
//any distance, which is the opposite of a falloff.
tfxINTERNAL inline tfxWideFloat tfx__wide_sample_force_profile(const tfx_force_resolved_t *force, tfxWideFloat profile_time) {
	const tfxWideFloat inside = tfxWideLess(profile_time, tfxWIDEONE.m);
	profile_time = tfxWideMin(profile_time, tfxWIDEONE.m);
	const tfx_graph_wide_t &profile = *force->profile;
	tfxWideFloat sample = (force->flags & tfx_force_resolved_flag_profile_is_bezier) ?
		tfx__wide_bezier_sampler(profile_time, profile.from, profile.curve1, profile.curve2, profile.to) :
		tfx__wide_linear_sampler(profile.from, profile.to, profile_time);
	return tfxWideAnd(inside, sample);
}

//A block of particles in their live locations' frames: inverse(location rotation) * (position - location) + anchor, or unmoved on a local bank
struct tfx_location_frame_t {
	tfxWideFloat position_x;
	tfxWideFloat position_y;
	tfxWideFloat position_z;
	tfxWideFloat rotation_x;
	tfxWideFloat rotation_y;
	tfxWideFloat rotation_z;
	tfxWideFloat rotation_w;
	tfxWideFloat alive_mask;
	tfxWideFloat location_time;		//Milliseconds, only with tfx_ctx_policy_flag_location_clock
	tfxU32 first_id;
	int alive_bits;
	bool rotated;
	bool shared_location;
};

//Each lane's harmonics at its location's own time, kept while the loop stays on one location and worked out per block when the locations mix
tfxINTERNAL inline void tfx__wide_location_fluctuation(const tfx_force_resolved_t *force, tfx_location_fluctuation_t &cache, const tfx_location_frame_t &frame, tfxWideFloat *harmonic_cos, tfxWideFloat *harmonic_sin) {
	if (frame.shared_location && cache.local_id == frame.first_id) {
		for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
			harmonic_cos[harmonic_index] = tfxWideSetSingle(cache.fluctuation.harmonic_cos[harmonic_index]);
			harmonic_sin[harmonic_index] = tfxWideSetSingle(cache.fluctuation.harmonic_sin[harmonic_index]);
		}
		return;
	}
	const tfx_vortex_fluctuation_turns_t &turns = force->vortex.turns;
	for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
		//Half a turn on and back again puts the turn in [-0.5, 0.5), so half its angle is in [-pi/2, pi/2) where the short polynomials hold
		tfxWideFloat turn = tfxWideMulAdd(frame.location_time, tfxWideSetSingle(turns.turns_per_millisecond[harmonic_index]), tfxWideSetSingle(turns.turn_offset[harmonic_index] + 0.5f));
		turn = tfxWideSub(tfxWideSub(turn, tfxWideFloor(turn)), tfxWIDEHALF.m);
		const tfxWideFloat half_angle = tfxWideMul(turn, tfxWIDEPI.m);
		const tfxWideFloat half_angle_squared = tfxWideMul(half_angle, half_angle);
		tfxWideFloat half_sine = tfxWideMulAdd(half_angle_squared, tfxWideSetSingle(-0.00018363f), tfxWideSetSingle(0.00830629f));
		half_sine = tfxWideMulAdd(half_angle_squared, half_sine, tfxWideSetSingle(-0.16664824f));
		half_sine = tfxWideMul(half_angle, tfxWideMulAdd(half_angle_squared, half_sine, tfxWideSetSingle(0.99999661f)));
		const tfxWideFloat half_cosine = tfxWideCos52s(half_angle);
		const tfxWideFloat weight = tfxWideSetSingle(turns.weight[harmonic_index]);
		harmonic_sin[harmonic_index] = tfxWideMul(weight, tfxWideMul(tfxWIDETWO.m, tfxWideMul(half_sine, half_cosine)));
		harmonic_cos[harmonic_index] = tfxWideMul(weight, tfxWideSub(tfxWIDEONE.m, tfxWideMul(tfxWIDETWO.m, tfxWideMul(half_sine, half_sine))));
	}
	if (frame.shared_location) {
		cache.local_id = frame.first_id;
		for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
			tfxWideArray lanes;
			lanes.m = harmonic_cos[harmonic_index];
			cache.fluctuation.harmonic_cos[harmonic_index] = lanes.a[0];
			lanes.m = harmonic_sin[harmonic_index];
			cache.fluctuation.harmonic_sin[harmonic_index] = lanes.a[0];
		}
	}
}

//Scales a vortex's strength by where the particle sits around the axis. cos/sin of n * angle come from powers of the unit arm as a complex number, so no angle is ever taken.
//At locations every lane brings its own harmonics
template <bool at_locations>
tfxINTERNAL inline tfxWideFloat tfx__wide_vortex_fluctuation(const tfx_force_resolved_t *force, tfxWideFloat radial_x, tfxWideFloat radial_y, tfxWideFloat radial_z, const tfxWideFloat *location_cos, const tfxWideFloat *location_sin) {
	const float *reference = force->vortex.reference;
	const float *reference_turn = force->vortex.reference_turn;
	const tfx_vortex_fluctuation_t &fluctuation = force->vortex.fluctuation;
	tfxWideFloat arm_real = tfxWideMul(radial_x, tfxWideSetSingle(reference[0]));
	arm_real = tfxWideMulAdd(radial_y, tfxWideSetSingle(reference[1]), arm_real);
	arm_real = tfxWideMulAdd(radial_z, tfxWideSetSingle(reference[2]), arm_real);
	tfxWideFloat arm_imaginary = tfxWideMul(radial_x, tfxWideSetSingle(reference_turn[0]));
	arm_imaginary = tfxWideMulAdd(radial_y, tfxWideSetSingle(reference_turn[1]), arm_imaginary);
	arm_imaginary = tfxWideMulAdd(radial_z, tfxWideSetSingle(reference_turn[2]), arm_imaginary);

	//The arm raised to the lobe count by squaring. The first factor is taken as it is rather than multiplied into one.
	tfxWideFloat power_real = arm_real;
	tfxWideFloat power_imaginary = arm_imaginary;
	bool have_power = false;
	tfxWideFloat base_real = arm_real;
	tfxWideFloat base_imaginary = arm_imaginary;
	for (tfxU32 exponent = fluctuation.lobes; exponent; exponent >>= 1) {
		if (exponent & 1) {
			if (have_power) {
				const tfxWideFloat next_real = tfxWideMulSub(power_real, base_real, tfxWideMul(power_imaginary, base_imaginary));
				power_imaginary = tfxWideMulAdd(power_real, base_imaginary, tfxWideMul(power_imaginary, base_real));
				power_real = next_real;
			} else {
				power_real = base_real;
				power_imaginary = base_imaginary;
				have_power = true;
			}
		}
		if (exponent > 1) {
			const tfxWideFloat next_real = tfxWideMulSub(base_real, base_real, tfxWideMul(base_imaginary, base_imaginary));
			base_imaginary = tfxWideMul(tfxWideAdd(base_real, base_real), base_imaginary);
			base_real = next_real;
		}
	}

	//Each further harmonic has one more lobe than the last, so it is one more multiply by the arm
	tfxWideFloat variation = tfxWIDEONE.m;
	for (tfxU32 harmonic_index = 0; harmonic_index != tfxVORTEX_FLUCTUATION_HARMONICS; ++harmonic_index) {
		if (harmonic_index > 0) {
			const tfxWideFloat next_real = tfxWideMulSub(power_real, arm_real, tfxWideMul(power_imaginary, arm_imaginary));
			power_imaginary = tfxWideMulAdd(power_real, arm_imaginary, tfxWideMul(power_imaginary, arm_real));
			power_real = next_real;
		}
		variation = tfxWideMulAdd(power_real, at_locations ? location_cos[harmonic_index] : tfxWideSetSingle(fluctuation.harmonic_cos[harmonic_index]), variation);
		variation = tfxWideMulAdd(power_imaginary, at_locations ? location_sin[harmonic_index] : tfxWideSetSingle(fluctuation.harmonic_sin[harmonic_index]), variation);
	}
	return variation;
}

//Adds one vortex's flow to the medium. This is the shape every position dependent force follows: offset the particle
//from the resolved origin, turn a distance into the profile's 0..1 coordinate, then accumulate
//strength * profile * direction. At locations the frame times the delay and the fluctuation by each lane's location.
template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_vortex_force(const tfx_force_resolved_t *force, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame, tfx_location_fluctuation_t *fluctuation_cache) {
	const tfxWideFloat axis_x = force->axis_x;
	const tfxWideFloat axis_y = force->axis_y;
	const tfxWideFloat axis_z = force->axis_z;
	const tfxWideFloat offset_x = tfxWideSub(ctx.position_x.m, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(ctx.position_y.m, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(ctx.position_z.m, force->origin_z);

	//Split the offset about the spin axis. What is left after the axial part is removed is the arm the particle
	//swings on, and its length - not the distance to the origin - is what the profile is sampled at, so the field
	//is a cylinder around the axis rather than a sphere around a point.
	tfxWideFloat axial_distance = tfxWideMul(offset_x, axis_x);
	axial_distance = tfxWideMulAdd(offset_y, axis_y, axial_distance);
	axial_distance = tfxWideMulAdd(offset_z, axis_z, axial_distance);
	tfxWideFloat radial_x = tfxWideSub(offset_x, tfxWideMul(axial_distance, axis_x));
	tfxWideFloat radial_y = tfxWideSub(offset_y, tfxWideMul(axial_distance, axis_y));
	tfxWideFloat radial_z = tfxWideSub(offset_z, tfxWideMul(axial_distance, axis_z));

	tfxWideFloat radial_length_squared = tfxWideMul(radial_x, radial_x);
	radial_length_squared = tfxWideMulAdd(radial_y, radial_y, radial_length_squared);
	radial_length_squared = tfxWideMulAdd(radial_z, radial_z, radial_length_squared);
	//Floored rather than branched on: a particle sitting exactly on the axis normalises to a zero arm instead of a
	//NaN, and a zero arm has no tangent to spin along, so it correctly feels nothing.
	const tfxWideFloat inverse_radial_length = tfxWideRSqrt(tfxWideMax(radial_length_squared, tfxWIDEEPSILON.m));
	radial_x = tfxWideMul(radial_x, inverse_radial_length);
	radial_y = tfxWideMul(radial_y, inverse_radial_length);
	radial_z = tfxWideMul(radial_z, inverse_radial_length);
	const tfxWideFloat radial_distance = tfxWideMul(radial_length_squared, inverse_radial_length);

	tfxWideFloat scale = tfxWideMul(force->strength,
		tfx__wide_sample_force_profile(force, tfxWideMul(radial_distance, force->falloff_scale)));
	if (force->flags & tfx_force_resolved_flag_fluctuating) {
		tfxWideFloat harmonic_cos[tfxVORTEX_FLUCTUATION_HARMONICS], harmonic_sin[tfxVORTEX_FLUCTUATION_HARMONICS];
		if (at_locations) {
			tfx__wide_location_fluctuation(force, *fluctuation_cache, *frame, harmonic_cos, harmonic_sin);
		}
		scale = tfxWideMul(scale, tfx__wide_vortex_fluctuation<at_locations>(force, radial_x, radial_y, radial_z, harmonic_cos, harmonic_sin));
	}
	if (at_locations && force->flags & tfx_force_resolved_flag_location_delay) {
		scale = tfxWideAnd(tfxWideGreaterEqual(frame->location_time, tfxWideSetSingle(force->location_delay)), scale);
	}

	//Spinning is the whole point of a vortex, so the tangential component is implicitly 1 and strength scales it.
	//The two ratios lean that flow inward or outward along the arm and up or down the axis.
	tfxWideFloat tangential_x, tangential_y, tangential_z;
	tfx__wide_cross_product(axis_x, axis_y, axis_z, &radial_x, &radial_y, &radial_z, &tangential_x, &tangential_y, &tangential_z);
	const tfxWideFloat radial_ratio = force->vortex.radial_ratio;
	const tfxWideFloat axial_ratio = force->vortex.axial_ratio;
	tfxWideFloat flow_x = tfxWideMulAdd(axis_x, axial_ratio, tfxWideMulAdd(radial_x, radial_ratio, tangential_x));
	tfxWideFloat flow_y = tfxWideMulAdd(axis_y, axial_ratio, tfxWideMulAdd(radial_y, radial_ratio, tangential_y));
	tfxWideFloat flow_z = tfxWideMulAdd(axis_z, axial_ratio, tfxWideMulAdd(radial_z, radial_ratio, tangential_z));

	ctx.medium_velocity_x = tfxWideMulAdd(flow_x, scale, ctx.medium_velocity_x);
	ctx.medium_velocity_y = tfxWideMulAdd(flow_y, scale, ctx.medium_velocity_y);
	ctx.medium_velocity_z = tfxWideMulAdd(flow_z, scale, ctx.medium_velocity_z);
}

//Adds one attract or repel force to the medium. The direction is the same sign as vortex's radial ratio, so a
//positive strength pushes out from the origin and a negative one pulls in.
template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_attract_force(const tfx_force_resolved_t *force, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	const tfxWideFloat offset_x = tfxWideSub(ctx.position_x.m, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(ctx.position_y.m, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(ctx.position_z.m, force->origin_z);

	tfxWideFloat length_squared = tfxWideMul(offset_x, offset_x);
	length_squared = tfxWideMulAdd(offset_y, offset_y, length_squared);
	length_squared = tfxWideMulAdd(offset_z, offset_z, length_squared);
	//Floored rather than branched on: a particle sitting exactly on the origin normalises to a zero vector rather
	//than a NaN, and has no direction to be pulled along anyway.
	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));
	const tfxWideFloat distance = tfxWideMul(length_squared, inverse_length);

	tfxWideFloat scale = tfxWideMul(force->strength,
		tfx__wide_sample_force_profile(force, tfxWideMul(distance, force->falloff_scale)));

	//Scaled by distance so the pull grows towards the edge of the field and eases off near the origin
	scale = tfxWideMul(scale, distance);
	if (at_locations && force->flags & tfx_force_resolved_flag_location_delay) {
		scale = tfxWideAnd(tfxWideGreaterEqual(frame->location_time, tfxWideSetSingle(force->location_delay)), scale);
	}

	ctx.medium_velocity_x = tfxWideMulAdd(tfxWideMul(offset_x, inverse_length), scale, ctx.medium_velocity_x);
	ctx.medium_velocity_y = tfxWideMulAdd(tfxWideMul(offset_y, inverse_length), scale, ctx.medium_velocity_y);
	ctx.medium_velocity_z = tfxWideMulAdd(tfxWideMul(offset_z, inverse_length), scale, ctx.medium_velocity_z);
}

//Adds one shockwave's push to the medium. An expanding shell centred on the origin: the profile is sampled across
//the shell rather than out from the centre, so a particle feels the wave only while the front is passing it, and
//the push is radially outward at the profile's magnitude. Sign follows attract and vortex's radial ratio, so a
//positive strength blows outward and a negative one sucks inward.
tfxINTERNAL inline void tfx__wide_apply_shockwave_force(const tfx_force_resolved_t *force, const tfxWideFloat front, tfx_position_policy_context &ctx) {
	const tfxWideFloat offset_x = tfxWideSub(ctx.position_x.m, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(ctx.position_y.m, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(ctx.position_z.m, force->origin_z);

	tfxWideFloat length_squared = tfxWideMul(offset_x, offset_x);
	length_squared = tfxWideMulAdd(offset_y, offset_y, length_squared);
	length_squared = tfxWideMulAdd(offset_z, offset_z, length_squared);
	//Floored rather than branched on: a particle sitting exactly on the origin normalises to a zero vector rather
	//than a NaN, and has no direction to be pushed along anyway.
	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));
	const tfxWideFloat distance = tfxWideMul(length_squared, inverse_length);

	//Measured backwards from the leading edge: 0 at the front itself, 1 one thickness behind it. That way the
	//profile reads front to tail and the radius the wave dies at bounds the field in space as well as in time.
	//The sampler kills the tail side at 1, so only the particles the wave has not reached yet need masking here.
	const tfxWideFloat profile_time = tfxWideMul(tfxWideSub(front, distance), force->falloff_scale);
	const tfxWideFloat reached = tfxWideGreaterEqual(profile_time, tfxWIDEZERO.m);
	const tfxWideFloat scale = tfxWideAnd(reached, tfxWideMul(force->strength, tfx__wide_sample_force_profile(force, profile_time)));

	ctx.medium_velocity_x = tfxWideMulAdd(tfxWideMul(offset_x, inverse_length), scale, ctx.medium_velocity_x);
	ctx.medium_velocity_y = tfxWideMulAdd(tfxWideMul(offset_y, inverse_length), scale, ctx.medium_velocity_y);
	ctx.medium_velocity_z = tfxWideMulAdd(tfxWideMul(offset_z, inverse_length), scale, ctx.medium_velocity_z);
}

//Each lane's front runs on its location's time. A spent lane's front goes far behind every particle so the reached mask drops it
tfxINTERNAL inline void tfx__wide_apply_location_shockwave_force(const tfx_force_resolved_t *force, const tfxWideFloat location_time, tfx_position_policy_context &ctx) {
	const tfxWideFloat front = tfxWideMulAdd(location_time, force->shockwave.front_speed, force->shockwave.front);
	const tfxWideFloat live = tfxWideLessEqual(front, force->shockwave.radius);
	tfx__wide_apply_shockwave_force(force, tfxWideOr(tfxWideAnd(live, front), tfxWideAndNot(live, tfxWideSetSingle(-FLT_MAX))), ctx);
}

tfxINTERNAL inline void tfx__wide_rotate_vec3(tfxWideFloat q_x, tfxWideFloat q_y, tfxWideFloat q_z, tfxWideFloat q_w, tfxWideFloat *x, tfxWideFloat *y, tfxWideFloat *z) {
	tfxWideFloat c_x = tfxWideAdd(tfxWideSub(tfxWideMul(*y, q_z), tfxWideMul(*z, q_y)), tfxWideMul(*x, q_w));
	tfxWideFloat c_y = tfxWideAdd(tfxWideSub(tfxWideMul(*z, q_x), tfxWideMul(*x, q_z)), tfxWideMul(*y, q_w));
	tfxWideFloat c_z = tfxWideAdd(tfxWideSub(tfxWideMul(*x, q_y), tfxWideMul(*y, q_x)), tfxWideMul(*z, q_w));

	*x = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_y, q_z), tfxWideMul(c_z, q_y)), tfxWIDETWO.m), *x);
	*y = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_z, q_x), tfxWideMul(c_x, q_z)), tfxWIDETWO.m), *y);
	*z = tfxWideAdd(tfxWideMul(tfxWideSub(tfxWideMul(c_x, q_y), tfxWideMul(c_y, q_x)), tfxWIDETWO.m), *z);
}

//What the emitter's age would be at this location: it waits out the spawn delay from the location's own age and loops the same way
tfxINTERNAL tfxFORCE_INLINE tfxWideFloat tfx__wide_location_time(const tfxWideFloat age, const tfx_control_work_entry_t *work_entry) {
	const tfxWideFloat running_time = tfxWideMax(tfxWideSub(age, tfxWideSetSingle(work_entry->location_delay)), tfxWideSetZero);
	const tfxWideFloat loops = tfxWideFloor(tfxWideMul(running_time, tfxWideSetSingle(work_entry->location_inverse_loop_length)));
	return tfxWideSub(running_time, tfxWideMul(loops, tfxWideSetSingle(work_entry->location_loop_length)));
}

//Forced inline because a call makes the hot loop save and restore every callee saved vector register on each block
tfxINTERNAL tfxFORCE_INLINE void tfx__wide_location_frame(tfxU32 index, const tfx_particle_soa_t &bank, const tfx_position_policy_context &ctx, tfx_location_frame_t &frame) {
	const tfx_control_work_entry_t *work_entry = ctx.work_entry;
	const tfx_user_spawn_locations_t *location_list = work_entry->force_locations;
	const tfx_vec3_t anchor = work_entry->force_location_anchor;
	const tfxWideFloat world_x = ctx.position_x.m;
	const tfxWideFloat world_y = ctx.position_y.m;
	const tfxWideFloat world_z = ctx.position_z.m;
	const bool in_place = work_entry->force_locations_in_place;
	const bool timed = (ctx.flags & tfx_ctx_policy_flag_location_clock) != 0;
	frame.rotated = !in_place && (location_list->flags & tfxUserSpawnLocationListFlags_has_rotation) != 0;
	frame.rotation_x = tfxWideSetZero;
	frame.rotation_y = tfxWideSetZero;
	frame.rotation_z = tfxWideSetZero;
	frame.rotation_w = tfxWIDEONE.m;
	frame.location_time = tfxWideSetZero;
	frame.alive_mask = tfxWideCast(tfxWideSetSinglei(-1));
	frame.alive_bits = (1 << tfxDataWidth) - 1;
	tfxWideInt rotation_xy = tfxWideSetZeroi;
	tfxWideInt rotation_zw = tfxWideSetZeroi;
	//A location's particles spawn as one contiguous run, so nearly every block shares one location and needs only one lookup
	const tfxU32 first_id = bank.spawn_location[index];
	const tfxWideInt local_ids = tfxWideLoadi((tfxWideIntLoader *)&bank.spawn_location[index]);
	frame.first_id = first_id;
	frame.shared_location = tfxWideMoveMask(tfxWideCast(tfxWideEqualsi(local_ids, tfxWideSetSinglei((int)first_id)))) == (1 << tfxDataWidth) - 1;
	if (frame.shared_location) {
		const tfxU32 slot = first_id & tfxSPAWN_LOCATION_SLOT_MASK;
		const bool live = slot < location_list->locations.current_size
			&& location_list->locations[slot].flags & tfxUserSpawnLocationFlags_active
			&& tfx__spawn_location_local_id(slot, location_list->locations[slot].generation) == first_id;
		if (!live) {
			frame.position_x = world_x;
			frame.position_y = world_y;
			frame.position_z = world_z;
			frame.alive_mask = tfxWideSetZero;
			frame.alive_bits = 0;
			frame.rotated = false;
			return;
		}
		const tfx_user_spawn_location_t &location = location_list->locations[slot];
		if (timed) {
			frame.location_time = tfx__wide_location_time(tfxWideSetSingle((float)location.age), work_entry);
		}
		if (in_place) {
			frame.position_x = world_x;
			frame.position_y = world_y;
			frame.position_z = world_z;
		} else if (frame.rotated) {
			frame.position_x = tfxWideSub(world_x, tfxWideSetSingle(location.position.x));
			frame.position_y = tfxWideSub(world_y, tfxWideSetSingle(location.position.y));
			frame.position_z = tfxWideSub(world_z, tfxWideSetSingle(location.position.z));
			rotation_xy = tfxWideSetSinglei((int)(tfxU32)(location.packed_rotation & 0xFFFFFFFF));
			rotation_zw = tfxWideSetSinglei((int)(tfxU32)(location.packed_rotation >> 32));
		} else {
			//The anchor folds into the location, so the common case is one translation
			frame.position_x = tfxWideSub(world_x, tfxWideSetSingle(location.position.x - anchor.x));
			frame.position_y = tfxWideSub(world_y, tfxWideSetSingle(location.position.y - anchor.y));
			frame.position_z = tfxWideSub(world_z, tfxWideSetSingle(location.position.z - anchor.z));
		}
	} else {
		tfxWideArray gathered_x, gathered_y, gathered_z, gathered_age;
		tfxWideArrayi gathered_alive, gathered_xy, gathered_zw;
		for (tfxU32 lane = 0; lane != tfxDataWidth; ++lane) {
			const tfxU32 local_id = bank.spawn_location[index + lane];
			const tfxU32 slot = local_id & tfxSPAWN_LOCATION_SLOT_MASK;
			tfx_vec3_t position = {};
			tfxU64 packed_rotation = tfxPACKED_W_QUATERNION;
			double age = 0.0;
			bool live = false;
			if (slot < location_list->locations.current_size) {
				const tfx_user_spawn_location_t &location = location_list->locations[slot];
				live = (location.flags & tfxUserSpawnLocationFlags_active) && tfx__spawn_location_local_id(slot, location.generation) == local_id;
				position = location.position;
				packed_rotation = location.packed_rotation;
				age = location.age;
			}
			gathered_age.a[lane] = (float)age;
			gathered_x.a[lane] = position.x;
			gathered_y.a[lane] = position.y;
			gathered_z.a[lane] = position.z;
			gathered_alive.a[lane] = live ? -1 : 0;
			gathered_xy.a[lane] = (int)(tfxU32)(packed_rotation & 0xFFFFFFFF);
			gathered_zw.a[lane] = (int)(tfxU32)(packed_rotation >> 32);
		}
		frame.alive_mask = tfxWideCast(gathered_alive.m);
		frame.alive_bits = tfxWideMoveMask(frame.alive_mask);
		if (timed) {
			frame.location_time = tfx__wide_location_time(gathered_age.m, work_entry);
		}
		if (in_place) {
			frame.position_x = world_x;
			frame.position_y = world_y;
			frame.position_z = world_z;
		} else {
			frame.position_x = tfxWideSub(world_x, gathered_x.m);
			frame.position_y = tfxWideSub(world_y, gathered_y.m);
			frame.position_z = tfxWideSub(world_z, gathered_z.m);
		}
		rotation_xy = gathered_xy.m;
		rotation_zw = gathered_zw.m;
		if (!in_place && !frame.rotated) {
			frame.position_x = tfxWideAdd(frame.position_x, tfxWideSetSingle(anchor.x));
			frame.position_y = tfxWideAdd(frame.position_y, tfxWideSetSingle(anchor.y));
			frame.position_z = tfxWideAdd(frame.position_z, tfxWideSetSingle(anchor.z));
		}
	}

	if (frame.rotated) {
		tfx__wide_unpack16bit(rotation_xy, rotation_zw, frame.rotation_x, frame.rotation_y, frame.rotation_z, frame.rotation_w);
		const tfxWideFloat sign_flip = tfxWideSetSingle(-0.f);
		tfx__wide_rotate_vec3(tfxWideXOr(frame.rotation_x, sign_flip), tfxWideXOr(frame.rotation_y, sign_flip), tfxWideXOr(frame.rotation_z, sign_flip), frame.rotation_w, &frame.position_x, &frame.position_y, &frame.position_z);
		frame.position_x = tfxWideAdd(frame.position_x, tfxWideSetSingle(anchor.x));
		frame.position_y = tfxWideAdd(frame.position_y, tfxWideSetSingle(anchor.y));
		frame.position_z = tfxWideAdd(frame.position_z, tfxWideSetSingle(anchor.z));
	}
}

//At locations the distance is measured in the location frame (a gone location has no field); distance ignores rotation, so the noise is never turned
template <bool at_locations>
tfxINTERNAL inline tfxWideFloat tfx__wide_noise_falloff(const tfx_force_resolved_t *force, const tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	const bool in_location_frame = at_locations && ctx.flags & tfx_ctx_policy_flag_location_noise;
	const tfxWideFloat offset_x = tfxWideSub(in_location_frame ? frame->position_x : ctx.position_x.m, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(in_location_frame ? frame->position_y : ctx.position_y.m, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(in_location_frame ? frame->position_z : ctx.position_z.m, force->origin_z);
	tfxWideFloat length_squared = tfxWideMul(offset_x, offset_x);
	length_squared = tfxWideMulAdd(offset_y, offset_y, length_squared);
	length_squared = tfxWideMulAdd(offset_z, offset_z, length_squared);
	//Floored rather than branched on, as in the other position dependent types: a particle sitting exactly on
	//the origin reads a zero distance instead of a NaN, which is the near end of the profile.
	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));
	const tfxWideFloat distance = tfxWideMul(length_squared, inverse_length);
	const tfxWideFloat falloff = tfx__wide_sample_force_profile(force, tfxWideMul(distance, force->falloff_scale));
	return in_location_frame ? tfxWideAnd(frame->alive_mask, falloff) : falloff;
}

//The lanes whose location has reached a wind or noise delay; a gone location's particles keep the flow
tfxINTERNAL inline tfxWideFloat tfx__wide_location_delay_reached(const tfx_force_resolved_t *force, const tfx_location_frame_t &frame) {
	const tfxWideFloat reached = tfxWideGreaterEqual(frame.location_time, tfxWideSetSingle(force->location_delay));
	return tfxWideOr(reached, tfxWideAndNot(frame.alive_mask, tfxWideCast(tfxWideSetSinglei(-1))));
}

template <bool at_locations>
tfxINTERNAL inline tfxWideFloat tfx__wide_noise_delay(const tfx_force_resolved_t *force, const tfx_location_frame_t *frame, tfxWideFloat amplitude) {
	if (at_locations && force->flags & tfx_force_resolved_flag_location_delay) {
		return tfxWideAnd(tfx__wide_location_delay_reached(force, *frame), amplitude);
	}
	return amplitude;
}

template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_noise_simplex_force(const tfx_force_resolved_t *force, tfx_particle_soa_t &bank, tfxU32 index, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	tfxWideFloat velocity_turbulance_time = ctx.velocity_turbulance_easing(ctx.life);
	ctx.lookup_velocity_turbulance = (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_is_bezier_graph) ?
		tfx__wide_bezier_sampler(velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.curve1, ctx.velocity_turbulance_graph->wide_graph.curve2, ctx.velocity_turbulance_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.to, velocity_turbulance_time);
	if (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_has_oscillator) {
		ctx.lookup_velocity_turbulance = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_velocity_turbulance, velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_oscillator);
	}

	tfxWideFloat noise_resolution_time = ctx.noise_resolution_easing(ctx.life);
	ctx.lookup_noise_resolution = (ctx.flags & tfx_ctx_policy_flag_noise_resolution_is_bezier_graph) ?
		tfx__wide_bezier_sampler(noise_resolution_time, ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.curve1, ctx.noise_resolution_graph->wide_graph.curve2, ctx.noise_resolution_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.to, noise_resolution_time);
	if (ctx.flags & tfx_ctx_policy_flag_noise_resolution_has_oscillator) {
		ctx.lookup_noise_resolution = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_noise_resolution, noise_resolution_time, ctx.noise_resolution_graph->wide_oscillator);
	}

	const tfxWideFloat noise_resolution = tfxWideLoad(&bank.noise_resolution[index]);
	const tfxWideFloat base_noise_offset_x = tfxWideLoad(&bank.noise_offset_x[index]);
	const tfxWideFloat base_noise_offset_y = tfxWideLoad(&bank.noise_offset_y[index]);
	const tfxWideFloat base_noise_offset_z = tfxWideLoad(&bank.noise_offset_z[index]);

	//The offset is a 3D translation of the sample position, one independent draw per axis at spawn.
	//It used to be a single scalar added to all three axes, which put every particle's offset on the
	//(1,1,1) diagonal - a one parameter family, so particles with nearby offsets sampled correlated
	//positions and the correlation was anisotropic. Same for value and curl noise.
	tfxWideFloat noise_offset_x = tfxWideMul(base_noise_offset_x, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_y = tfxWideMul(base_noise_offset_y, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_z = tfxWideMul(base_noise_offset_z, ctx.overall_scale_wide);

	tfx__readbarrier;

	ctx.lookup_noise_resolution = tfxWideMul(tfxWideMul(ctx.lookup_noise_resolution, noise_resolution), ctx.overall_scale_wide);
	tfxWideFloat x = tfxWideAdd(tfxWideDiv(ctx.position_x.m, ctx.lookup_noise_resolution), noise_offset_x);
	tfxWideFloat y = tfxWideAdd(tfxWideDiv(ctx.position_y.m, ctx.lookup_noise_resolution), noise_offset_y);
	tfxWideFloat z = tfxWideAdd(tfxWideDiv(ctx.position_z.m, ctx.lookup_noise_resolution), noise_offset_z);

	tfxWideFloat y_offset = tfxWideAdd(y, tfxWideAdd(tfxWIDENOISEOFFSET.m, ctx.life));
	tfxWideFloat z_offset = tfxWideAdd(z, tfxWideAdd(tfxWIDENOISEOFFSET.m, ctx.life));

	tfxWideFloat noise_x = tfx__wide_simplex_noise_3d(x, y, z);
	tfxWideFloat noise_y = tfx__wide_simplex_noise_3d(x, y_offset, z);
	tfxWideFloat noise_z = tfx__wide_simplex_noise_3d(x, y, z_offset);

	tfxWideFloat l = tfxWideMul(noise_x, noise_x);
	l = tfxWideAdd(l, tfxWideMul(noise_y, noise_y));
	l = tfxWideAdd(l, tfxWideMul(noise_z, noise_z));
	l = tfxWideRSqrt(tfxWideMax(l, tfxWIDEEPSILON.m));
	noise_x = tfxWideMul(noise_x, l);
	noise_y = tfxWideMul(noise_y, l);
	noise_z = tfxWideMul(noise_z, l);

	//strength already carries the effect's global noise scalar, folded in at setup.
	tfxWideFloat amplitude = tfxWideMul(force->strength, ctx.lookup_velocity_turbulance);

	//If the noise has a bounded radius then calculate the falloff, if radius is 0 then this is skipped.
	if (force->flags & tfx_force_resolved_flag_bounded) {
		amplitude = tfxWideMul(amplitude, tfx__wide_noise_falloff<at_locations>(force, ctx, frame));
	}
	amplitude = tfx__wide_noise_delay<at_locations>(force, frame, amplitude);

	noise_x = tfxWideMul(amplitude, noise_x);
	noise_y = tfxWideMul(amplitude, noise_y);
	noise_z = tfxWideMul(amplitude, noise_z);

	if (ctx.flags & tfx_ctx_policy_flag_anisotropic_noise) {
		tfx__wide_split_medium_velocity(ctx, tfxWideLoad(&bank.velocity_x[index]), tfxWideLoad(&bank.velocity_y[index]), tfxWideLoad(&bank.velocity_z[index]), noise_x, noise_y, noise_z);
	}

	ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, noise_x);
	ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, noise_y);
	ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, noise_z);
}

template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_noise_curl_force(const tfx_force_resolved_t *force, tfx_particle_soa_t &bank, tfxU32 index, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	tfxWideFloat velocity_turbulance_time = ctx.velocity_turbulance_easing(ctx.life);
	ctx.lookup_velocity_turbulance = (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_is_bezier_graph) ?
		tfx__wide_bezier_sampler(velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.curve1, ctx.velocity_turbulance_graph->wide_graph.curve2, ctx.velocity_turbulance_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.to, velocity_turbulance_time);
	if (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_has_oscillator) {
		ctx.lookup_velocity_turbulance = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_velocity_turbulance, velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_oscillator);
	}

	tfxWideFloat noise_resolution_time = ctx.noise_resolution_easing(ctx.life);
	ctx.lookup_noise_resolution = (ctx.flags & tfx_ctx_policy_flag_noise_resolution_is_bezier_graph) ?
		tfx__wide_bezier_sampler(noise_resolution_time, ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.curve1, ctx.noise_resolution_graph->wide_graph.curve2, ctx.noise_resolution_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.to, noise_resolution_time);
	if (ctx.flags & tfx_ctx_policy_flag_noise_resolution_has_oscillator) {
		ctx.lookup_noise_resolution = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_noise_resolution, noise_resolution_time, ctx.noise_resolution_graph->wide_oscillator);
	}

	const tfxWideFloat noise_resolution = tfxWideLoad(&bank.noise_resolution[index]);
	const tfxWideFloat base_noise_offset_x = tfxWideLoad(&bank.noise_offset_x[index]);
	const tfxWideFloat base_noise_offset_y = tfxWideLoad(&bank.noise_offset_y[index]);
	const tfxWideFloat base_noise_offset_z = tfxWideLoad(&bank.noise_offset_z[index]);

	tfxWideFloat noise_offset_x = tfxWideMul(base_noise_offset_x, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_y = tfxWideMul(base_noise_offset_y, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_z = tfxWideMul(base_noise_offset_z, ctx.overall_scale_wide);

	tfx__readbarrier;

	ctx.lookup_noise_resolution = tfxWideMul(tfxWideMul(ctx.lookup_noise_resolution, noise_resolution), ctx.overall_scale_wide);
	tfxWideFloat x = tfxWideAdd(tfxWideDiv(ctx.position_x.m, ctx.lookup_noise_resolution), noise_offset_x);
	tfxWideFloat y = tfxWideAdd(tfxWideDiv(ctx.position_y.m, ctx.lookup_noise_resolution), noise_offset_y);
	tfxWideFloat z = tfxWideAdd(tfxWideDiv(ctx.position_z.m, ctx.lookup_noise_resolution), noise_offset_z);

	// Bridson curl noise from the analytic gradients of three potentials
	//Folds in the gradient's skipped x32 and matches the RMS of the finite difference curl this replaced, so velocity_turbulance tuning carries over
	const tfxWideFloat curl_scale = tfxWideSetSingle(30.857f);

	// Push psi2 and psi3 into decorrelated regions. Life drift gives the field a gentle
	// time evolution per particle in addition to the noise_offset advection already in x/y/z.
	const tfxWideFloat psi2_shift = tfxWideAdd(tfxWIDENOISEOFFSET.m, ctx.life);
	const tfxWideFloat psi3_shift = tfxWideAdd(tfxWideAdd(tfxWIDENOISEOFFSET.m, tfxWIDENOISEOFFSET.m), ctx.life);

	const tfxWideFloat x2 = tfxWideAdd(x, psi2_shift);
	const tfxWideFloat y2 = tfxWideAdd(y, psi2_shift);
	const tfxWideFloat z2 = tfxWideAdd(z, psi2_shift);

	const tfxWideFloat x3 = tfxWideAdd(x, psi3_shift);
	const tfxWideFloat y3 = tfxWideAdd(y, psi3_shift);
	const tfxWideFloat z3 = tfxWideAdd(z, psi3_shift);

	//Each potential only needs two of its three partials; the unused one is dead code once inlined
	tfxWideFloat dpsi1_dx, dpsi1_dy, dpsi1_dz;
	tfxWideFloat dpsi2_dx, dpsi2_dy, dpsi2_dz;
	tfxWideFloat dpsi3_dx, dpsi3_dy, dpsi3_dz;
	tfx__wide_simplex_noise_3d_gradient(x, y, z, dpsi1_dx, dpsi1_dy, dpsi1_dz);
	tfx__wide_simplex_noise_3d_gradient(x2, y2, z2, dpsi2_dx, dpsi2_dy, dpsi2_dz);
	tfx__wide_simplex_noise_3d_gradient(x3, y3, z3, dpsi3_dx, dpsi3_dy, dpsi3_dz);

	// v = curl(psi)
	tfxWideFloat noise_x = tfxWideMul(tfxWideSub(dpsi3_dy, dpsi2_dz), curl_scale);
	tfxWideFloat noise_y = tfxWideMul(tfxWideSub(dpsi1_dz, dpsi3_dx), curl_scale);
	tfxWideFloat noise_z = tfxWideMul(tfxWideSub(dpsi2_dx, dpsi1_dy), curl_scale);

	//strength already carries the effect's global noise scalar, folded in at setup.
	tfxWideFloat amplitude = tfxWideMul(force->strength, ctx.lookup_velocity_turbulance);

	//If the noise has a bounded radius then calculate the falloff, if radius is 0 then this is skipped.
	if (force->flags & tfx_force_resolved_flag_bounded) {
		amplitude = tfxWideMul(amplitude, tfx__wide_noise_falloff<at_locations>(force, ctx, frame));
	}
	amplitude = tfx__wide_noise_delay<at_locations>(force, frame, amplitude);

	noise_x = tfxWideMul(amplitude, noise_x);
	noise_y = tfxWideMul(amplitude, noise_y);
	noise_z = tfxWideMul(amplitude, noise_z);

	if (ctx.flags & tfx_ctx_policy_flag_anisotropic_noise) {
		tfx__wide_split_medium_velocity(ctx, tfxWideLoad(&bank.velocity_x[index]), tfxWideLoad(&bank.velocity_y[index]), tfxWideLoad(&bank.velocity_z[index]), noise_x, noise_y, noise_z);
	}

	ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, noise_x);
	ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, noise_y);
	ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, noise_z);
}

template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_noise_value_force(const tfx_force_resolved_t *force, tfx_particle_soa_t &bank, tfxU32 index, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	tfxWideFloat velocity_turbulance_time = ctx.velocity_turbulance_easing(ctx.life);
	ctx.lookup_velocity_turbulance = (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_is_bezier_graph) ?
		tfx__wide_bezier_sampler(velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.curve1, ctx.velocity_turbulance_graph->wide_graph.curve2, ctx.velocity_turbulance_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.velocity_turbulance_graph->wide_graph.from, ctx.velocity_turbulance_graph->wide_graph.to, velocity_turbulance_time);
	if (ctx.flags & tfx_ctx_policy_flag_velocity_turbulance_has_oscillator) {
		ctx.lookup_velocity_turbulance = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_velocity_turbulance, velocity_turbulance_time, ctx.velocity_turbulance_graph->wide_oscillator);
	}

	tfxWideFloat noise_resolution_time = ctx.noise_resolution_easing(ctx.life);
	ctx.lookup_noise_resolution = (ctx.flags & tfx_ctx_policy_flag_noise_resolution_is_bezier_graph) ?
		tfx__wide_bezier_sampler(noise_resolution_time, ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.curve1, ctx.noise_resolution_graph->wide_graph.curve2, ctx.noise_resolution_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.noise_resolution_graph->wide_graph.from, ctx.noise_resolution_graph->wide_graph.to, noise_resolution_time);
	if (ctx.flags & tfx_ctx_policy_flag_noise_resolution_has_oscillator) {
		ctx.lookup_noise_resolution = tfxOSCILLATOR_WIDE_APPLY(ctx.lookup_noise_resolution, noise_resolution_time, ctx.noise_resolution_graph->wide_oscillator);
	}

	const tfxWideFloat noise_resolution = tfxWideLoad(&bank.noise_resolution[index]);
	const tfxWideFloat base_noise_offset_x = tfxWideLoad(&bank.noise_offset_x[index]);
	const tfxWideFloat base_noise_offset_y = tfxWideLoad(&bank.noise_offset_y[index]);
	const tfxWideFloat base_noise_offset_z = tfxWideLoad(&bank.noise_offset_z[index]);

	tfxWideFloat noise_offset_x = tfxWideMul(base_noise_offset_x, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_y = tfxWideMul(base_noise_offset_y, ctx.overall_scale_wide);
	tfxWideFloat noise_offset_z = tfxWideMul(base_noise_offset_z, ctx.overall_scale_wide);

	tfx__readbarrier;

	ctx.lookup_noise_resolution = tfxWideMul(tfxWideMul(ctx.lookup_noise_resolution, noise_resolution), ctx.overall_scale_wide);
	tfxWideFloat x = tfxWideAdd(tfxWideDiv(ctx.position_x.m, ctx.lookup_noise_resolution), noise_offset_x);
	tfxWideFloat y = tfxWideAdd(tfxWideDiv(ctx.position_y.m, ctx.lookup_noise_resolution), noise_offset_y);
	tfxWideFloat z = tfxWideAdd(tfxWideDiv(ctx.position_z.m, ctx.lookup_noise_resolution), noise_offset_z);

	tfxWideFloat noise_x, noise_y, noise_z;
	tfx__wide_value_noise_3d(x, y, z, noise_x, noise_y, noise_z);

	tfxWideFloat l = tfxWideMul(noise_x, noise_x);
	l = tfxWideAdd(l, tfxWideMul(noise_y, noise_y));
	l = tfxWideAdd(l, tfxWideMul(noise_z, noise_z));
	l = tfxWideRSqrt(tfxWideMax(l, tfxWIDEEPSILON.m));
	noise_x = tfxWideMul(noise_x, l);
	noise_y = tfxWideMul(noise_y, l);
	noise_z = tfxWideMul(noise_z, l);

	//strength already carries the effect's global noise scalar, folded in at setup.
	tfxWideFloat amplitude = tfxWideMul(force->strength, ctx.lookup_velocity_turbulance);

	//If the noise has a bounded radius then calculate the falloff, if radius is 0 then this is skipped.
	if (force->flags & tfx_force_resolved_flag_bounded) {
		amplitude = tfxWideMul(amplitude, tfx__wide_noise_falloff<at_locations>(force, ctx, frame));
	}
	amplitude = tfx__wide_noise_delay<at_locations>(force, frame, amplitude);

	noise_x = tfxWideMul(amplitude, noise_x);
	noise_y = tfxWideMul(amplitude, noise_y);
	noise_z = tfxWideMul(amplitude, noise_z);

	if (ctx.flags & tfx_ctx_policy_flag_anisotropic_noise) {
		tfx__wide_split_medium_velocity(ctx, tfxWideLoad(&bank.velocity_x[index]), tfxWideLoad(&bank.velocity_y[index]), tfxWideLoad(&bank.velocity_z[index]), noise_x, noise_y, noise_z);
	}

	ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, noise_x);
	ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, noise_y);
	ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, noise_z);
}

template <bool at_locations>
tfxINTERNAL inline void tfx__wide_apply_white_noise_force(const tfx_force_resolved_t *force, tfx_particle_soa_t &bank, tfxU32 index, tfx_position_policy_context &ctx, const tfx_location_frame_t *frame) {
	tfxWideInt uid = tfxWideLoadi((tfxWideIntLoader *)&bank.uid[index]);

	tfxWideFloat motion_randomness_time = ctx.motion_randomness_easing(ctx.life);
	tfxWideFloat lookup_motion_randomness = (ctx.flags & tfx_ctx_policy_flag_motion_randomness_is_bezier_graph) ?
		tfx__wide_bezier_sampler(motion_randomness_time, ctx.motion_randomness_graph->wide_graph.from, ctx.motion_randomness_graph->wide_graph.curve1, ctx.motion_randomness_graph->wide_graph.curve2, ctx.motion_randomness_graph->wide_graph.to) :
		tfx__wide_linear_sampler(ctx.motion_randomness_graph->wide_graph.from, ctx.motion_randomness_graph->wide_graph.to, motion_randomness_time);
	if (ctx.flags & tfx_ctx_policy_flag_motion_randomness_has_oscillator) {
		lookup_motion_randomness = tfxOSCILLATOR_WIDE_APPLY(lookup_motion_randomness, motion_randomness_time, ctx.motion_randomness_graph->wide_oscillator);
	}
	//The effect's global noise scalar is already folded into force->strength at setup.
	const tfxWideFloat influence = tfxWideMul(ctx.motion_randomness_base, lookup_motion_randomness);

	const tfxWideFloat inv_period_scale = tfxWideSetSingle(1.f / (250.f * 300.f));      // resolution 300 -> 250ms bucket

	const tfxWideInt axis_x = tfxWideSetSinglei(0x1b56c4f9);
	const tfxWideInt axis_y = tfxWideSetSinglei(0x68e31da4);
	const tfxWideInt axis_z = tfxWideSetSinglei(0xb5297a4d);
	const tfxWideInt axis_phase = tfxWideSetSinglei(0x27d4eb2f);

	const tfxWideFloat phase_offset = tfxWideMul(tfxWideAdd(tfxWideMul(tfx__wide_white_unit(uid, axis_phase), tfxWideSetSingle(0.5f)), tfxWideSetSingle(0.5f)), tfxWideSetSingle(256.f)); // [0,256) buckets

	const tfxWideFloat resolution = tfxWideLoad(&bank.noise_resolution[index]);
	const tfxWideFloat age = tfxWideLoad(&bank.age[index]);
	tfxWideFloat phase = tfxWideAdd(phase_offset, tfxWideMul(age, tfxWideMul(resolution, inv_period_scale)));
	tfxWideInt bucket = tfxWideConverti(phase);                                          // floor (phase >= 0)
	tfxWideFloat frac = tfxWideSub(phase, tfxWideConvert(bucket));
	frac = tfxWideMul(tfxWideMul(frac, frac), tfxWideSub(tfxWideSetSingle(3.f), tfxWideMul(tfxWideSetSingle(2.f), frac))); // smoothstep

	const tfxWideInt dir_seed      = tfx__wide_seedgen_base(bucket, uid);
	const tfxWideInt dir_seed_next = tfx__wide_seedgen_base(tfxWideAddi(bucket, tfxWIDEONEi.m), uid);

	const tfxWideFloat one_minus_frac = tfxWideSub(tfxWIDEONE.m, frac);
	tfxWideFloat noise_x = tfxWideAdd(tfxWideMul(tfx__wide_white_unit(dir_seed, axis_x), one_minus_frac), tfxWideMul(tfx__wide_white_unit(dir_seed_next, axis_x), frac));
	tfxWideFloat noise_y = tfxWideAdd(tfxWideMul(tfx__wide_white_unit(dir_seed, axis_y), one_minus_frac), tfxWideMul(tfx__wide_white_unit(dir_seed_next, axis_y), frac));
	tfxWideFloat noise_z = tfxWideAdd(tfxWideMul(tfx__wide_white_unit(dir_seed, axis_z), one_minus_frac), tfxWideMul(tfx__wide_white_unit(dir_seed_next, axis_z), frac));

	tfxWideFloat length_squared = tfxWideMul(noise_x, noise_x);
	length_squared = tfxWideAdd(length_squared, tfxWideMul(noise_y, noise_y));
	length_squared = tfxWideAdd(length_squared, tfxWideMul(noise_z, noise_z));
	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));

	//Absolute units/sec/sec like every other acceleration. Scaling this by ctx.velocity left an emitter
	//driven by a spawn impulse and forces with no motion randomness at all.
	tfxWideFloat amplitude = tfxWideMul(force->strength, tfxWideMul(influence, inverse_length));

	//If the noise has a bounded radius then calculate the falloff, if radius is 0 then this is skipped.
	if (force->flags & tfx_force_resolved_flag_bounded) {
		amplitude = tfxWideMul(amplitude, tfx__wide_noise_falloff<at_locations>(force, ctx, frame));
	}
	amplitude = tfx__wide_noise_delay<at_locations>(force, frame, amplitude);

	noise_x = tfxWideMul(amplitude, noise_x);
	noise_y = tfxWideMul(amplitude, noise_y);
	noise_z = tfxWideMul(amplitude, noise_z);

	if (ctx.flags & tfx_ctx_policy_flag_anisotropic_noise) {
		tfx__wide_split_medium_velocity(ctx, tfxWideLoad(&bank.velocity_x[index]), tfxWideLoad(&bank.velocity_y[index]), tfxWideLoad(&bank.velocity_z[index]), noise_x, noise_y, noise_z);
	}

	ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, noise_x);
	ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, noise_y);
	ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, noise_z);
}

//Evaluates the per location runs in each particle's location frame, the field a relative particle there feels
//Forced inline because a call makes the hot loop save and restore every callee saved vector register on each block
tfxINTERNAL tfxFORCE_INLINE void tfx__wide_apply_location_forces(const tfx_location_frame_t &frame, tfx_position_policy_context &ctx) {
	if (frame.alive_bits == 0) {
		return;
	}
	const tfx_control_work_entry_t *work_entry = ctx.work_entry;
	const tfxWideFloat world_x = ctx.position_x.m;
	const tfxWideFloat world_y = ctx.position_y.m;
	const tfxWideFloat world_z = ctx.position_z.m;
	ctx.position_x.m = frame.position_x;
	ctx.position_y.m = frame.position_y;
	ctx.position_z.m = frame.position_z;

	//Only a block that turns its flow back or masks out a gone location needs the flow on its own
	const bool separate = frame.rotated || frame.alive_bits != (1 << tfxDataWidth) - 1;
	const tfxWideFloat medium_x = ctx.medium_velocity_x;
	const tfxWideFloat medium_y = ctx.medium_velocity_y;
	const tfxWideFloat medium_z = ctx.medium_velocity_z;
	if (separate) {
		ctx.medium_velocity_x = tfxWideSetZero;
		ctx.medium_velocity_y = tfxWideSetZero;
		ctx.medium_velocity_z = tfxWideSetZero;
	}
	const tfxU32 vortex_end = work_entry->force_group_start[tfxForceVortex] + work_entry->force_group_count[tfxForceVortex];
	for (tfxU32 force_index = work_entry->force_location_start[tfxForceVortex]; force_index != vortex_end; ++force_index) {
		tfx__wide_apply_vortex_force<true>(&work_entry->resolved_forces[force_index], ctx, &frame, &ctx.location_fluctuations[force_index]);
	}
	const tfxU32 attract_end = work_entry->force_group_start[tfxForceAttract] + work_entry->force_group_count[tfxForceAttract];
	for (tfxU32 force_index = work_entry->force_location_start[tfxForceAttract]; force_index != attract_end; ++force_index) {
		tfx__wide_apply_attract_force<true>(&work_entry->resolved_forces[force_index], ctx, &frame);
	}
	const tfxU32 shockwave_end = work_entry->force_group_start[tfxForceShockwave] + work_entry->force_group_count[tfxForceShockwave];
	for (tfxU32 force_index = work_entry->force_location_start[tfxForceShockwave]; force_index != shockwave_end; ++force_index) {
		tfx__wide_apply_location_shockwave_force(&work_entry->resolved_forces[force_index], frame.location_time, ctx);
	}
	if (separate) {
		if (frame.rotated) {
			tfx__wide_rotate_vec3(frame.rotation_x, frame.rotation_y, frame.rotation_z, frame.rotation_w, &ctx.medium_velocity_x, &ctx.medium_velocity_y, &ctx.medium_velocity_z);
		}
		ctx.medium_velocity_x = tfxWideAdd(medium_x, tfxWideAnd(frame.alive_mask, ctx.medium_velocity_x));
		ctx.medium_velocity_y = tfxWideAdd(medium_y, tfxWideAnd(frame.alive_mask, ctx.medium_velocity_y));
		ctx.medium_velocity_z = tfxWideAdd(medium_z, tfxWideAnd(frame.alive_mask, ctx.medium_velocity_z));
	}
	ctx.position_x.m = world_x;
	ctx.position_y.m = world_y;
	ctx.position_z.m = world_z;
}

//The per location runs get their own chain, because their code in the loop costs every other forces emitter registers even when it never runs
template <bool at_locations>
struct tfx_apply_forces_policy {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		if (!(ctx.flags & tfx_ctx_policy_flag_forces)) {
			return;
		}
		//Produce only - assign, never accumulate. See the lifetime note on medium_velocity_x. The pre-summed wind
		//vector seeds the accumulator, then each position dependent group adds to it.
		ctx.medium_velocity_x = ctx.force_medium_x;
		ctx.medium_velocity_y = ctx.force_medium_y;
		ctx.medium_velocity_z = ctx.force_medium_z;

		const tfx_control_work_entry_t *work_entry = ctx.work_entry;
		if (ctx.flags & tfx_ctx_policy_flag_has_position_forces) {
			const tfxU32 vortex_start = work_entry->force_group_start[tfxForceVortex];
			const tfxU32 vortex_end = work_entry->force_location_start[tfxForceVortex];
			for (tfxU32 force_index = vortex_start; force_index != vortex_end; ++force_index) {
				tfx__wide_apply_vortex_force<false>(&work_entry->resolved_forces[force_index], ctx, nullptr, nullptr);
			}
			const tfxU32 attract_start = work_entry->force_group_start[tfxForceAttract];
			const tfxU32 attract_end = work_entry->force_location_start[tfxForceAttract];
			for (tfxU32 force_index = attract_start; force_index != attract_end; ++force_index) {
				tfx__wide_apply_attract_force<false>(&work_entry->resolved_forces[force_index], ctx, nullptr);
			}
			const tfxU32 shockwave_start = work_entry->force_group_start[tfxForceShockwave];
			const tfxU32 shockwave_end = work_entry->force_location_start[tfxForceShockwave];
			for (tfxU32 force_index = shockwave_start; force_index != shockwave_end; ++force_index) {
				const tfx_force_resolved_t *force = &work_entry->resolved_forces[force_index];
				tfx__wide_apply_shockwave_force(force, force->shockwave.front, ctx);
			}
		}
		//This chain only runs when the setup found location forces, location noise or a location clock, so the frame is always needed
		tfx_location_frame_t location_frame;
		const tfx_location_frame_t *frame = nullptr;
		if (at_locations) {
			tfx__wide_location_frame(index, bank, ctx, location_frame);
			frame = &location_frame;
			//Only winds some locations haven't reached get here, the rest are in the summed flow
			const tfxU32 wind_end = work_entry->force_group_start[tfxForceWind] + work_entry->force_group_count[tfxForceWind];
			for (tfxU32 force_index = work_entry->force_group_start[tfxForceWind]; force_index != wind_end; ++force_index) {
				const tfx_force_resolved_t *force = &work_entry->resolved_forces[force_index];
				const tfxWideFloat on = tfx__wide_location_delay_reached(force, location_frame);
				ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, tfxWideAnd(on, force->axis_x));
				ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, tfxWideAnd(on, force->axis_y));
				ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, tfxWideAnd(on, force->axis_z));
			}
			if (ctx.flags & tfx_ctx_policy_flag_location_forces) {
				tfx__wide_apply_location_forces(location_frame, ctx);
			}
		}

		//Note:There can only be one noise type in the forces so no need for for loop here
		if (work_entry->force_group_count[tfxForceNoise]) {
			const tfxU32 noise_index = work_entry->force_group_start[tfxForceNoise];
			switch (work_entry->resolved_forces[noise_index].noise.algorithm) {
				case tfxSimplexNoise:
					tfx__wide_apply_noise_simplex_force<at_locations>(&work_entry->resolved_forces[noise_index], bank, index, ctx, frame);
					break;
				case tfxCurlNoise:
					tfx__wide_apply_noise_curl_force<at_locations>(&work_entry->resolved_forces[noise_index], bank, index, ctx, frame);
					break;
				case tfxValueNoise:
					tfx__wide_apply_noise_value_force<at_locations>(&work_entry->resolved_forces[noise_index], bank, index, ctx, frame);
					break;
				case tfxWhiteNoise:
					tfx__wide_apply_white_noise_force<at_locations>(&work_entry->resolved_forces[noise_index], bank, index, ctx, frame);
					break;
				default:
					break;
			}
		}
	}
};
typedef tfx_apply_forces_policy<false> tfx_apply_forces;
typedef tfx_apply_forces_policy<true> tfx_apply_location_forces;

//Global position forces share the exact emitter math but gate each SIMD block on outer/inner radius squared before rsqrt and profile sampling
tfxINTERNAL inline void tfx__wide_apply_global_vortex_force(const tfx_force_resolved_t *force, float outer_radius_sq, tfxWideFloat position_x, tfxWideFloat position_y, tfxWideFloat position_z, tfxWideFloat &medium_x, tfxWideFloat &medium_y, tfxWideFloat &medium_z) {
	const tfxWideFloat axis_x = force->axis_x;
	const tfxWideFloat axis_y = force->axis_y;
	const tfxWideFloat axis_z = force->axis_z;
	const tfxWideFloat offset_x = tfxWideSub(position_x, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(position_y, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(position_z, force->origin_z);

	tfxWideFloat axial_distance = tfxWideMul(offset_x, axis_x);
	axial_distance = tfxWideMulAdd(offset_y, axis_y, axial_distance);
	axial_distance = tfxWideMulAdd(offset_z, axis_z, axial_distance);
	tfxWideFloat radial_x = tfxWideSub(offset_x, tfxWideMul(axial_distance, axis_x));
	tfxWideFloat radial_y = tfxWideSub(offset_y, tfxWideMul(axial_distance, axis_y));
	tfxWideFloat radial_z = tfxWideSub(offset_z, tfxWideMul(axial_distance, axis_z));

	tfxWideFloat radial_length_squared = tfxWideMul(radial_x, radial_x);
	radial_length_squared = tfxWideMulAdd(radial_y, radial_y, radial_length_squared);
	radial_length_squared = tfxWideMulAdd(radial_z, radial_z, radial_length_squared);
	if (tfxWideMoveMask(tfxWideLess(radial_length_squared, tfxWideSetSingle(outer_radius_sq))) == 0) {
		return;
	}

	const tfxWideFloat inverse_radial_length = tfxWideRSqrt(tfxWideMax(radial_length_squared, tfxWIDEEPSILON.m));
	radial_x = tfxWideMul(radial_x, inverse_radial_length);
	radial_y = tfxWideMul(radial_y, inverse_radial_length);
	radial_z = tfxWideMul(radial_z, inverse_radial_length);
	const tfxWideFloat radial_distance = tfxWideMul(radial_length_squared, inverse_radial_length);

	tfxWideFloat scale = tfxWideMul(force->strength,
		tfx__wide_sample_force_profile(force, tfxWideMul(radial_distance, force->falloff_scale)));
	if (force->flags & tfx_force_resolved_flag_fluctuating) {
		scale = tfxWideMul(scale, tfx__wide_vortex_fluctuation<false>(force, radial_x, radial_y, radial_z, nullptr, nullptr));
	}

	tfxWideFloat tangential_x, tangential_y, tangential_z;
	tfx__wide_cross_product(axis_x, axis_y, axis_z, &radial_x, &radial_y, &radial_z, &tangential_x, &tangential_y, &tangential_z);
	const tfxWideFloat radial_ratio = force->vortex.radial_ratio;
	const tfxWideFloat axial_ratio = force->vortex.axial_ratio;
	tfxWideFloat flow_x = tfxWideMulAdd(axis_x, axial_ratio, tfxWideMulAdd(radial_x, radial_ratio, tangential_x));
	tfxWideFloat flow_y = tfxWideMulAdd(axis_y, axial_ratio, tfxWideMulAdd(radial_y, radial_ratio, tangential_y));
	tfxWideFloat flow_z = tfxWideMulAdd(axis_z, axial_ratio, tfxWideMulAdd(radial_z, radial_ratio, tangential_z));

	medium_x = tfxWideMulAdd(flow_x, scale, medium_x);
	medium_y = tfxWideMulAdd(flow_y, scale, medium_y);
	medium_z = tfxWideMulAdd(flow_z, scale, medium_z);
}

tfxINTERNAL inline void tfx__wide_apply_global_attract_force(const tfx_force_resolved_t *force, float outer_radius_sq, tfxWideFloat position_x, tfxWideFloat position_y, tfxWideFloat position_z, tfxWideFloat &medium_x, tfxWideFloat &medium_y, tfxWideFloat &medium_z) {
	const tfxWideFloat offset_x = tfxWideSub(position_x, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(position_y, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(position_z, force->origin_z);

	tfxWideFloat length_squared = tfxWideMul(offset_x, offset_x);
	length_squared = tfxWideMulAdd(offset_y, offset_y, length_squared);
	length_squared = tfxWideMulAdd(offset_z, offset_z, length_squared);
	if (tfxWideMoveMask(tfxWideLess(length_squared, tfxWideSetSingle(outer_radius_sq))) == 0) {
		return;
	}

	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));
	const tfxWideFloat distance = tfxWideMul(length_squared, inverse_length);

	tfxWideFloat scale = tfxWideMul(force->strength,
		tfx__wide_sample_force_profile(force, tfxWideMul(distance, force->falloff_scale)));
	scale = tfxWideMul(scale, distance);

	medium_x = tfxWideMulAdd(tfxWideMul(offset_x, inverse_length), scale, medium_x);
	medium_y = tfxWideMulAdd(tfxWideMul(offset_y, inverse_length), scale, medium_y);
	medium_z = tfxWideMulAdd(tfxWideMul(offset_z, inverse_length), scale, medium_z);
}

tfxINTERNAL inline void tfx__wide_apply_global_shockwave_force(const tfx_force_resolved_t *force, float outer_radius_sq, float inner_radius_sq, tfxWideFloat position_x, tfxWideFloat position_y, tfxWideFloat position_z, tfxWideFloat &medium_x, tfxWideFloat &medium_y, tfxWideFloat &medium_z) {
	const tfxWideFloat offset_x = tfxWideSub(position_x, force->origin_x);
	const tfxWideFloat offset_y = tfxWideSub(position_y, force->origin_y);
	const tfxWideFloat offset_z = tfxWideSub(position_z, force->origin_z);

	tfxWideFloat length_squared = tfxWideMul(offset_x, offset_x);
	length_squared = tfxWideMulAdd(offset_y, offset_y, length_squared);
	length_squared = tfxWideMulAdd(offset_z, offset_z, length_squared);
	const tfxWideFloat in_shell = tfxWideAnd(tfxWideLessEqual(length_squared, tfxWideSetSingle(outer_radius_sq)), tfxWideGreaterEqual(length_squared, tfxWideSetSingle(inner_radius_sq)));
	if (tfxWideMoveMask(in_shell) == 0) {
		return;
	}

	const tfxWideFloat inverse_length = tfxWideRSqrt(tfxWideMax(length_squared, tfxWIDEEPSILON.m));
	const tfxWideFloat distance = tfxWideMul(length_squared, inverse_length);

	const tfxWideFloat profile_time = tfxWideMul(tfxWideSub(force->shockwave.front, distance), force->falloff_scale);
	const tfxWideFloat reached = tfxWideGreaterEqual(profile_time, tfxWIDEZERO.m);
	const tfxWideFloat scale = tfxWideAnd(reached, tfxWideMul(force->strength, tfx__wide_sample_force_profile(force, profile_time)));

	medium_x = tfxWideMulAdd(tfxWideMul(offset_x, inverse_length), scale, medium_x);
	medium_y = tfxWideMulAdd(tfxWideMul(offset_y, inverse_length), scale, medium_y);
	medium_z = tfxWideMulAdd(tfxWideMul(offset_z, inverse_length), scale, medium_z);
}

//Forced inline so the hot loop stays flat without spilling callee-saved vector registers per block
tfxINTERNAL tfxFORCE_INLINE void tfx__wide_eval_global_position_forces(tfx_stage stage, tfxWideFloat position_x, tfxWideFloat position_y, tfxWideFloat position_z, tfxWideFloat &medium_x, tfxWideFloat &medium_y, tfxWideFloat &medium_z) {
	const tfxU32 vortex_start = stage->global_force_group_start[tfxForceVortex];
	const tfxU32 vortex_end = vortex_start + stage->global_force_group_count[tfxForceVortex];
	for (tfxU32 force_index = vortex_start; force_index != vortex_end; ++force_index) {
		tfx__wide_apply_global_vortex_force(&stage->resolved_global_forces[force_index], stage->global_force_outer_radius_sq[force_index], position_x, position_y, position_z, medium_x, medium_y, medium_z);
	}
	const tfxU32 attract_start = stage->global_force_group_start[tfxForceAttract];
	const tfxU32 attract_end = attract_start + stage->global_force_group_count[tfxForceAttract];
	for (tfxU32 force_index = attract_start; force_index != attract_end; ++force_index) {
		tfx__wide_apply_global_attract_force(&stage->resolved_global_forces[force_index], stage->global_force_outer_radius_sq[force_index], position_x, position_y, position_z, medium_x, medium_y, medium_z);
	}
	const tfxU32 shockwave_start = stage->global_force_group_start[tfxForceShockwave];
	const tfxU32 shockwave_end = shockwave_start + stage->global_force_group_count[tfxForceShockwave];
	for (tfxU32 force_index = shockwave_start; force_index != shockwave_end; ++force_index) {
		tfx__wide_apply_global_shockwave_force(&stage->resolved_global_forces[force_index], stage->global_force_outer_radius_sq[force_index], stage->global_force_inner_radius_sq[force_index], position_x, position_y, position_z, medium_x, medium_y, medium_z);
	}
}

struct tfx_apply_global_forces {
	static inline void apply(tfxU32 index, tfx_stage stage, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfx__wide_eval_global_position_forces(stage, ctx.position_x.m, ctx.position_y.m, ctx.position_z.m, ctx.medium_velocity_x, ctx.medium_velocity_y, ctx.medium_velocity_z);
	}
};

struct tfx_apply_global_forces_relative {
	static inline void apply(tfxU32 index, tfx_stage stage, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		const tfx_particle_emitter_state_t *emitter = ctx.emitter;
		const tfxWideFloat emitter_qx = tfxWideSetSingle(emitter->rotation.x);
		const tfxWideFloat emitter_qy = tfxWideSetSingle(emitter->rotation.y);
		const tfxWideFloat emitter_qz = tfxWideSetSingle(emitter->rotation.z);
		const tfxWideFloat emitter_qw = tfxWideSetSingle(emitter->rotation.w);
		const tfxWideFloat sign_flip = tfxWideSetSingle(-0.f);
		const tfx_user_spawn_locations_t *location_list = ctx.global_relative_locations;

		if (!location_list) {
			tfxWideFloat world_x = tfxWideAdd(ctx.position_x.m, tfxWideSetSingle(ctx.global_relative_handle.x));
			tfxWideFloat world_y = tfxWideAdd(ctx.position_y.m, tfxWideSetSingle(ctx.global_relative_handle.y));
			tfxWideFloat world_z = tfxWideAdd(ctx.position_z.m, tfxWideSetSingle(ctx.global_relative_handle.z));
			tfx__wide_rotate_vec3(emitter_qx, emitter_qy, emitter_qz, emitter_qw, &world_x, &world_y, &world_z);
			world_x = tfxWideMulAdd(world_x, ctx.overall_scale_wide, tfxWideSetSingle(emitter->world_position.x));
			world_y = tfxWideMulAdd(world_y, ctx.overall_scale_wide, tfxWideSetSingle(emitter->world_position.y));
			world_z = tfxWideMulAdd(world_z, ctx.overall_scale_wide, tfxWideSetSingle(emitter->world_position.z));

			tfxWideFloat global_medium_x = tfxWideSetZero;
			tfxWideFloat global_medium_y = tfxWideSetZero;
			tfxWideFloat global_medium_z = tfxWideSetZero;
			tfx__wide_eval_global_position_forces(stage, world_x, world_y, world_z, global_medium_x, global_medium_y, global_medium_z);

			tfx__wide_rotate_vec3(tfxWideXOr(emitter_qx, sign_flip), tfxWideXOr(emitter_qy, sign_flip), tfxWideXOr(emitter_qz, sign_flip), emitter_qw, &global_medium_x, &global_medium_y, &global_medium_z);
			ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, global_medium_x);
			ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, global_medium_y);
			ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, global_medium_z);
			return;
		}

		const bool has_rotation = (location_list->flags & tfxUserSpawnLocationListFlags_has_rotation) != 0;
		const bool need_position_forces = stage->resolved_global_force_count != 0;
		const bool include_wind = (ctx.flags & tfx_ctx_policy_flag_global_relative_wind) != 0;

		tfxWideFloat location_x = tfxWideSetZero;
		tfxWideFloat location_y = tfxWideSetZero;
		tfxWideFloat location_z = tfxWideSetZero;
		tfxWideInt rotation_xy = tfxWideSetZeroi;
		tfxWideInt rotation_zw = tfxWideSetZeroi;
		tfxWideFloat alive_mask = tfxWideCast(tfxWideSetSinglei(-1));
		int alive_bits = (1 << tfxDataWidth) - 1;

		//A location's particles spawn as one contiguous run, so nearly every block shares one location and needs only one lookup
		const tfxU32 first_id = bank.spawn_location[index];
		const tfxWideInt local_ids = tfxWideLoadi((tfxWideIntLoader *)&bank.spawn_location[index]);
		const bool shared_location = tfxWideMoveMask(tfxWideCast(tfxWideEqualsi(local_ids, tfxWideSetSinglei((int)first_id)))) == (1 << tfxDataWidth) - 1;
		if (shared_location) {
			const tfxU32 slot = first_id & tfxSPAWN_LOCATION_SLOT_MASK;
			const bool live = slot < location_list->locations.current_size
				&& (location_list->locations[slot].flags & tfxUserSpawnLocationFlags_active)
				&& tfx__spawn_location_local_id(slot, location_list->locations[slot].generation) == first_id;
			if (!live) {
				return;
			}
			const tfx_user_spawn_location_t &location = location_list->locations[slot];
			if (need_position_forces) {
				location_x = tfxWideSetSingle(location.position.x);
				location_y = tfxWideSetSingle(location.position.y);
				location_z = tfxWideSetSingle(location.position.z);
			}
			if (has_rotation) {
				rotation_xy = tfxWideSetSinglei((int)(tfxU32)(location.packed_rotation & 0xFFFFFFFF));
				rotation_zw = tfxWideSetSinglei((int)(tfxU32)(location.packed_rotation >> 32));
			}
		} else {
			tfxWideArray gathered_x, gathered_y, gathered_z;
			tfxWideArrayi gathered_alive, gathered_xy, gathered_zw;
			for (tfxU32 lane = 0; lane != tfxDataWidth; ++lane) {
				const tfxU32 local_id = bank.spawn_location[index + lane];
				const tfxU32 slot = local_id & tfxSPAWN_LOCATION_SLOT_MASK;
				tfx_vec3_t position = {};
				tfxU64 packed_rotation = tfxPACKED_W_QUATERNION;
				bool live = false;
				if (slot < location_list->locations.current_size) {
					const tfx_user_spawn_location_t &location = location_list->locations[slot];
					live = (location.flags & tfxUserSpawnLocationFlags_active) && tfx__spawn_location_local_id(slot, location.generation) == local_id;
					position = location.position;
					packed_rotation = location.packed_rotation;
				}
				gathered_x.a[lane] = position.x;
				gathered_y.a[lane] = position.y;
				gathered_z.a[lane] = position.z;
				gathered_alive.a[lane] = live ? -1 : 0;
				gathered_xy.a[lane] = (int)(tfxU32)(packed_rotation & 0xFFFFFFFF);
				gathered_zw.a[lane] = (int)(tfxU32)(packed_rotation >> 32);
			}
			alive_mask = tfxWideCast(gathered_alive.m);
			alive_bits = tfxWideMoveMask(alive_mask);
			if (alive_bits == 0) {
				return;
			}
			location_x = gathered_x.m;
			location_y = gathered_y.m;
			location_z = gathered_z.m;
			rotation_xy = gathered_xy.m;
			rotation_zw = gathered_zw.m;
		}

		tfxWideFloat location_qx = tfxWideSetZero;
		tfxWideFloat location_qy = tfxWideSetZero;
		tfxWideFloat location_qz = tfxWideSetZero;
		tfxWideFloat location_qw = tfxWIDEONE.m;
		if (has_rotation) {
			tfx__wide_unpack16bit(rotation_xy, rotation_zw, location_qx, location_qy, location_qz, location_qw);
		}

		tfxWideFloat global_medium_x = include_wind ? tfxWideSetSingle(stage->global_wind_medium.x) : tfxWideSetZero;
		tfxWideFloat global_medium_y = include_wind ? tfxWideSetSingle(stage->global_wind_medium.y) : tfxWideSetZero;
		tfxWideFloat global_medium_z = include_wind ? tfxWideSetSingle(stage->global_wind_medium.z) : tfxWideSetZero;

		if (need_position_forces) {
			tfxWideFloat world_x = tfxWideAdd(ctx.position_x.m, tfxWideSetSingle(ctx.global_relative_handle.x));
			tfxWideFloat world_y = tfxWideAdd(ctx.position_y.m, tfxWideSetSingle(ctx.global_relative_handle.y));
			tfxWideFloat world_z = tfxWideAdd(ctx.position_z.m, tfxWideSetSingle(ctx.global_relative_handle.z));
			tfx__wide_rotate_vec3(emitter_qx, emitter_qy, emitter_qz, emitter_qw, &world_x, &world_y, &world_z);
			if (has_rotation) {
				tfx__wide_rotate_vec3(location_qx, location_qy, location_qz, location_qw, &world_x, &world_y, &world_z);
			}
			world_x = tfxWideMulAdd(world_x, ctx.overall_scale_wide, location_x);
			world_y = tfxWideMulAdd(world_y, ctx.overall_scale_wide, location_y);
			world_z = tfxWideMulAdd(world_z, ctx.overall_scale_wide, location_z);
			tfx__wide_eval_global_position_forces(stage, world_x, world_y, world_z, global_medium_x, global_medium_y, global_medium_z);
		}

		if (has_rotation) {
			tfx__wide_rotate_vec3(tfxWideXOr(location_qx, sign_flip), tfxWideXOr(location_qy, sign_flip), tfxWideXOr(location_qz, sign_flip), location_qw, &global_medium_x, &global_medium_y, &global_medium_z);
		}
		tfx__wide_rotate_vec3(tfxWideXOr(emitter_qx, sign_flip), tfxWideXOr(emitter_qy, sign_flip), tfxWideXOr(emitter_qz, sign_flip), emitter_qw, &global_medium_x, &global_medium_y, &global_medium_z);
		if (alive_bits != (1 << tfxDataWidth) - 1) {
			global_medium_x = tfxWideAnd(alive_mask, global_medium_x);
			global_medium_y = tfxWideAnd(alive_mask, global_medium_y);
			global_medium_z = tfxWideAnd(alive_mask, global_medium_z);
		}
		ctx.medium_velocity_x = tfxWideAdd(ctx.medium_velocity_x, global_medium_x);
		ctx.medium_velocity_y = tfxWideAdd(ctx.medium_velocity_y, global_medium_y);
		ctx.medium_velocity_z = tfxWideAdd(ctx.medium_velocity_z, global_medium_z);
	}
};


struct tfx_apply_velocity {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideInt velocity_normal = tfxWideLoadi((tfxWideIntLoader *)&bank.velocity_normal[index]);
		tfxWideFloat normal_x, normal_y, normal_z;
		tfx__wide_unpack10bit(velocity_normal, normal_x, normal_y, normal_z);

		tfxWideFloat age = tfxWideLoad(&bank.age[index]);
		tfxWideFloat previous_velocity_x = tfxWideLoad(&bank.velocity_x[index]);
		tfxWideFloat previous_velocity_y = tfxWideLoad(&bank.velocity_y[index]);
		tfxWideFloat previous_velocity_z = tfxWideLoad(&bank.velocity_z[index]);

		tfxWideInt particle_uid = tfxWideSetZeroi;
		if (ctx.flags & (tfx_ctx_policy_flag_spawn_impulse_on_loop | tfx_ctx_policy_flag_drag_variation)) {
			particle_uid = tfxWideLoadi((tfxWideIntLoader *)&bank.uid[index]);
		}

		if (ctx.flags & tfx_ctx_policy_flag_spawn_impulse_on_loop) {
			//Handle the impulse adding back to velocity after the age loops back to 0
			tfxWideFloat draw = tfx__wide_white_unit(particle_uid, tfxWideSetSinglei(tfxSPAWN_IMPULSE_HASH_AXIS));
			tfxWideFloat impulse = tfxWideAdd(ctx.spawn_impulse, tfxWideMul(draw, ctx.spawn_impulse_variation));
			tfxWideFloat relaunched = tfxWideEquals(age, tfxWideSetZero);
			previous_velocity_x = tfxWideOr(tfxWideAnd(relaunched, tfxWideMul(normal_x, impulse)), tfxWideAndNot(relaunched, previous_velocity_x));
			previous_velocity_y = tfxWideOr(tfxWideAnd(relaunched, tfxWideMul(normal_y, impulse)), tfxWideAndNot(relaunched, previous_velocity_y));
			previous_velocity_z = tfxWideOr(tfxWideAnd(relaunched, tfxWideMul(normal_z, impulse)), tfxWideAndNot(relaunched, previous_velocity_z));
		}

		tfxWideFloat acceleration_x = tfxWideMul(normal_x, ctx.velocity);
		tfxWideFloat acceleration_y = tfxWideMul(normal_y, ctx.velocity);
		tfxWideFloat acceleration_z = tfxWideMul(normal_z, ctx.velocity);

		tfxWideFloat medium_velocity_x = ctx.medium_velocity_x;
		tfxWideFloat medium_velocity_y = ctx.medium_velocity_y;
		tfxWideFloat medium_velocity_z = ctx.medium_velocity_z;

		acceleration_x = tfxWideAdd(acceleration_x, medium_velocity_x);
		acceleration_y = tfxWideAdd(acceleration_y, medium_velocity_y);
		acceleration_z = tfxWideAdd(acceleration_z, medium_velocity_z);

		//Weight
		acceleration_y = tfxWideSub(acceleration_y, ctx.weight);
		ctx.weight = tfxWideSetZero;

		tfxWideFloat age_fraction = tfxWideMin(tfxWideDiv(age, pm->frame_length_wide), tfxWIDEONE.m);

		tfxWideFloat frame_fraction = tfxWideMulAdd(ctx.drag_alpha_age_scale, tfxWideSub(age_fraction, tfxWIDEONE.m), tfxWIDEONE.m);
		tfxWideFloat particle_drag_alpha = ctx.drag_alpha;
		tfxWideFloat particle_acceleration_scale = ctx.acceleration_scale;
		if (ctx.flags & tfx_ctx_policy_flag_drag_variation) {
			tfxWideFloat draw = tfxWideMulAdd(tfx__wide_white_unit(particle_uid, tfxWideSetSinglei(tfxDRAG_VARIATION_HASH_AXIS)), tfxWIDEHALF.m, tfxWIDEHALF.m);
			particle_drag_alpha = tfxWideMulAdd(ctx.drag_alpha_variation, draw, particle_drag_alpha);
			particle_acceleration_scale = tfxWideMulAdd(ctx.acceleration_scale_variation, draw, particle_acceleration_scale);
		}
		tfxWideFloat drag_alpha = tfxWideMul(particle_drag_alpha, frame_fraction);
		tfxWideFloat acceleration_scale = tfxWideMul(particle_acceleration_scale, frame_fraction);
		tfxWideFloat one_minus_drag_alpha = tfxWideSub(tfxWIDEONE.m, drag_alpha);

		ctx.velocity_x = tfxWideAdd(tfxWideMul(one_minus_drag_alpha, previous_velocity_x), tfxWideMul(acceleration_scale, acceleration_x));
		ctx.velocity_y = tfxWideAdd(tfxWideMul(one_minus_drag_alpha, previous_velocity_y), tfxWideMul(acceleration_scale, acceleration_y));
		ctx.velocity_z = tfxWideAdd(tfxWideMul(one_minus_drag_alpha, previous_velocity_z), tfxWideMul(acceleration_scale, acceleration_z));

		tfxWideStore(&bank.velocity_x[index], ctx.velocity_x);
		tfxWideStore(&bank.velocity_y[index], ctx.velocity_y);
		tfxWideStore(&bank.velocity_z[index], ctx.velocity_z);
	}
};

struct tfx_apply_load_position {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.position_x.m = tfxWideLoad(&bank.position_x[index]);
		ctx.position_y.m = tfxWideLoad(&bank.position_y[index]);
		ctx.position_z.m = tfxWideLoad(&bank.position_z[index]);
	}
};

struct tfx_apply_load_path {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.path_position = tfxWideLoad(&bank.path_position[index]);
		ctx.path_offset = tfxWideLoad(&bank.path_offset[index]);
		ctx.path_scale_variation = tfxWideLoad(&bank.path_scale_variation[index]);
	}
};

struct tfx_apply_update_path_position {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.path_position = tfxWideAdd(ctx.path_position, tfxWideMul(ctx.velocity, pm->update_time_wide));
	}
};

struct tfx_apply_update_path_position_trajectory {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.path_position = tfxWideMul(ctx.lookup_velocity, ctx.node_count);
	}
};

struct tfx_apply_path_end_kill {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		//Kill if the particle has reached the end of the path
		tfxWideInt remove_flag = tfxWideSetSinglei(tfxParticleFlags_remove);
		tfxWideInt remove_flags = tfxWideAndi(remove_flag, tfxWideOri(tfxWideCasti(tfxWideLess(ctx.path_position, tfxWideSetZero)), tfxWideCasti(tfxWideGreaterEqual(ctx.path_position, ctx.node_count))));
		ctx.path_position = tfxWideMax(ctx.path_position, tfxWideSetZero);
		tfxWideInt flags = tfxWideLoadi((tfxWideIntLoader *)&bank.flags_single_loop_count[index]);
		flags = tfxWideOri(flags, remove_flags);
		tfxWideStorei((tfxWideIntLoader *)&bank.flags_single_loop_count[index], flags);
	}
};

struct tfx_apply_path_end_loop {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		//Reposition if the particle is travelling along the path
		tfxWideFloat at_end = tfxWideGreaterEqual(ctx.path_position, ctx.node_count);
		ctx.path_position = tfxWideSub(ctx.path_position, tfxWideAnd(at_end, ctx.node_count));
		tfxWideInt flags = tfxWideLoadi((tfxWideIntLoader *)&bank.flags_single_loop_count[index]);
		flags = tfxWideOri(flags, tfxWideAndi(ctx.capture_after_transform_flag, tfxWideCasti(at_end)));
		at_end = tfxWideLess(ctx.path_position, tfxWideSetZero);
		ctx.path_position = tfxWideAdd(ctx.path_position, tfxWideAnd(at_end, ctx.node_count));
		flags = tfxWideOri(flags, tfxWideAndi(ctx.capture_after_transform_flag, tfxWideCasti(at_end)));
		tfxWideStorei((tfxWideIntLoader *)&bank.flags_single_loop_count[index], flags);
	}
};

struct tfx_apply_path_position {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		//A particle waiting for the head bump keeps ageing past its path's end, and the spline reads nodes index to index + 3, so keep both on it
		tfxWideFloat sample_position = tfxWideMin(tfxWideMax(ctx.path_position, tfxWideSetZero), ctx.node_count);
		tfxWideArrayi node_index;
		node_index.m = tfxWideConverti(tfxWideMin(sample_position, tfxWideSub(ctx.node_count, tfxWIDEONE.m)));
		tfxWideArray t;
		t.m = tfxWideSub(sample_position, tfxWideConvert(node_index.m));
		tfxWideArray point_x;
		tfxWideArray point_z;
		tfx__wide_catmull_rom_spline_3d(&node_index, t.m, ctx.path->buffers.node_soa.x, ctx.path->buffers.node_soa.y, ctx.path->buffers.node_soa.z, &point_x.m, &ctx.position_y.m, &point_z.m);
		if (ctx.path->settings.extrusion_type == tfxExtrusionArc) {
			tfxWideFloat radius = tfxWideAdd(tfxWideMul(point_x.m, point_x.m), tfxWideMul(point_z.m, point_z.m));
			tfxWideFloat length_mask = tfxWideGreater(radius, tfxWideSetZero);
			//rsqrt(0) is infinite, so a point on the Y axis would make 0 * inf = NaN
			radius = tfxWideAnd(length_mask, tfxWideMul(tfxWideRSqrt(radius), radius));
			tfxWideArray angle;
			tfxWideArray rx;
			tfxWideArray rz;
			angle.m = tfxWideAtan2(point_z.m, point_x.m);
			angle.m = tfxWideAnd(length_mask, angle.m);
			angle.m = tfxWideAdd(angle.m, ctx.path_offset);
			tfxWideSinCos(angle.m, &rz.m, &rx.m);
			ctx.position_x.m = tfxWideMul(rx.m, radius);
			ctx.position_z.m = tfxWideMul(rz.m, radius);
		} else {
			ctx.position_x.m = tfxWideAdd(point_x.m, ctx.path_offset);
			ctx.position_z.m = point_z.m;
		}
		ctx.position_x.m = tfxWideAdd(ctx.position_x.m, ctx.emitter_offset_x);
		ctx.position_y.m = tfxWideAdd(ctx.position_y.m, ctx.emitter_offset_y);
		ctx.position_z.m = tfxWideAdd(ctx.position_z.m, ctx.emitter_offset_z);
		if (ctx.emitter->state_flags & tfxEmitterStateFlags_has_rotated_path) {
			tfxWideArrayi quat_xy, quat_zw;
			for (int i = 0; i < tfxDataWidth; i++) {
				tfxU64 q = bank.quaternion[index + i];
				quat_xy.a[i] = (int)(uint32_t)(q & 0xFFFFFFFF);
				quat_zw.a[i] = (int)(uint32_t)(q >> 32);
			}
			tfx__wide_transform_packed_quaternion_vec3(&quat_xy.m, &quat_zw.m, &ctx.position_x.m, &ctx.position_y.m, &ctx.position_z.m);
		}
	}
};

struct tfx_apply_path_scale_variation {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		ctx.position_x.m = tfxWideMul(ctx.position_x.m, ctx.path_scale_variation);
		ctx.position_y.m = tfxWideMul(ctx.position_y.m, ctx.path_scale_variation);
		ctx.position_z.m = tfxWideMul(ctx.position_z.m, ctx.path_scale_variation);
	}
};


struct tfx_apply_store_path_position_edge_traversal {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideStore(&bank.position_x[index], tfxWideMul(ctx.position_x.m, ctx.emitter_width));
		tfxWideStore(&bank.position_y[index], tfxWideMul(ctx.position_y.m, ctx.emitter_height));
		tfxWideStore(&bank.position_z[index], tfxWideMul(ctx.position_z.m, ctx.emitter_depth));
		tfxWideStore(&bank.path_position[index], ctx.path_position);
	}
};

struct tfx_apply_position {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideFloat age = tfxWideLoad(&bank.age[index]);
		tfxWideFloat age_fraction = tfxWideMin(tfxWideDiv(age, pm->frame_length_wide), tfxWIDEONE.m);
		ctx.velocity_y = tfxWideSub(ctx.velocity_y, ctx.weight);
		ctx.velocity_x = tfxWideMul(tfxWideMul(tfxWideMul(ctx.velocity_x, pm->update_time_wide), ctx.velocity_adjuster), age_fraction);
		ctx.velocity_y = tfxWideMul(tfxWideMul(tfxWideMul(ctx.velocity_y, pm->update_time_wide), ctx.velocity_adjuster), age_fraction);
		ctx.velocity_z = tfxWideMul(tfxWideMul(tfxWideMul(ctx.velocity_z, pm->update_time_wide), ctx.velocity_adjuster), age_fraction);
		ctx.position_x.m = tfxWideAdd(ctx.position_x.m, tfxWideMul(ctx.velocity_x, ctx.overall_scale_wide));
		ctx.position_y.m = tfxWideAdd(ctx.position_y.m, tfxWideMul(ctx.velocity_y, ctx.overall_scale_wide));
		ctx.position_z.m = tfxWideAdd(ctx.position_z.m, tfxWideMul(ctx.velocity_z, ctx.overall_scale_wide));
		tfxWideStore(&bank.position_x[index], ctx.position_x.m);
		tfxWideStore(&bank.position_y[index], ctx.position_y.m);
		tfxWideStore(&bank.position_z[index], ctx.position_z.m);
	}
};

struct tfx_apply_position_line_trajectory {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideFloat path_scale_variation = tfxWideLoad(&bank.path_scale_variation[index]);
		ctx.position_x.m = tfxWideSetZero;
		ctx.position_y.m = tfxWideMul(tfxWideMul(tfxWideMul(ctx.lookup_velocity, ctx.emitter_height), ctx.overall_scale_wide), path_scale_variation);
		ctx.position_z.m = tfxWideSetZero;
		if (ctx.emitter->state_properties.control_profile & tfxEmitterControlProfile_rotated_line) {
			tfxWideArrayi quat_xy, quat_zw;
			for (int i = 0; i < tfxDataWidth; i++) {
				tfxU64 q = bank.quaternion[index + i];
				quat_xy.a[i] = (int)(uint32_t)(q & 0xFFFFFFFF);
				quat_zw.a[i] = (int)(uint32_t)(q >> 32);
			}
			tfx__wide_transform_packed_quaternion_vec3(&quat_xy.m, &quat_zw.m, &ctx.position_x.m, &ctx.position_y.m, &ctx.position_z.m);
		}
	}
};

struct tfx_apply_store_position {
	static inline void apply(tfxU32 index, tfx_stage pm, tfx_particle_soa_t &bank, tfx_position_policy_context &ctx) {
		tfxWideStore(&bank.position_x[index], ctx.position_x.m);
		tfxWideStore(&bank.position_y[index], ctx.position_y.m);
		tfxWideStore(&bank.position_z[index], ctx.position_z.m);
	}
};

template <typename... Policies>
void tfx__setup_particles_position(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);

template <typename... Policies>
void tfx__update_particles_position(tfx_control_work_entry_t *work_entry, tfx_position_policy_context &ctx);

//--------------------------------
//effect manager internal functions
//--------------------------------
tfxINTERNAL tfx_vec3_t tfx__random_vector_in_cone(tfx_random_t *random, tfx_vec3_t cone_direction, float cone_angle);
tfxINTERNAL tfx_vec3_t tfx__vector_in_cone(tfx_vec3_t cone_direction, float z, float phi);
tfxINTERNAL void tfx__update_effect(tfx_stage pm, tfxU32 index, tfxU32 parent_index = tfxINVALID);
tfxINTERNAL void tfx__update_emitter(tfx_work_queue_t *work_queue, void *data);
tfxINTERNAL void tfx__update_ribbon_bucket_emitters(tfx_work_queue_t *work_queue, void *data);
tfxINTERNAL bool tfx__update_ribbon_lag_ring(tfx_stage pm, tfx_ribbon_bucket_t *bucket, tfx_ribbon_emitter_state_t *ribbon_emitter, float lag_time, bool teleported);
tfxINTERNAL void tfx__free_ribbon_lag_ring(tfx_ribbon_bucket_t *bucket, tfx_ribbon_emitter_state_t *ribbon_emitter);
tfxINTERNAL void tfx__update_ribbon_emitter(tfxU32 ribbon_index, tfx_work_queue_t *work_queue, void *data);
tfxINTERNAL tfxU32 tfx__new_sprites_needed(tfx_stage pm, tfx_spawn_work_entry_t *entry, tfxU32 index, tfx_effect_state_t *parent, tfx_shared_properties_t *shared_properties);
tfxINTERNAL bool tfx__has_single_decay(const tfx_shared_properties_t *shared_properties);
tfxINTERNAL tfxU32 tfx__new_ribbons_needed(tfx_stage pm, tfx_ribbon_work_entry_t *entry, tfxU32 index, tfx_effect_state_t *parent, tfx_shared_properties_t *shared_properties);
tfxINTERNAL void tfx__update_emitter_state(tfx_stage pm, tfx_particle_emitter_state_t &emitter, tfxU32 parent_index, const tfx_parent_spawn_controls_t *parent_spawn_controls, tfx_spawn_work_entry_t *entry);
tfxINTERNAL void tfx__update_ribbon_emitter_state(tfx_stage pm, tfx_ribbon_emitter_state_t &ribbon, tfxU32 parent_index, const tfx_parent_spawn_controls_t *parent_spawn_controls, tfx_ribbon_work_entry_t *entry);
tfxINTERNAL void tfx__update_effect_state(tfx_stage pm, tfxU32 index);
tfxINTERNAL tfx_stage tfx__next_global_stage();

tfxINTERNAL void tfx__spawn_particles(tfx_stage pm, tfx_spawn_work_entry_t *work_entry);
tfxINTERNAL tfx_spawn_range_t tfx__resolve_spawn_life(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_spawn_range_t tfx__resolve_spawn_weight(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_spawn_size_t tfx__resolve_spawn_size(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_spawn_spin_t tfx__resolve_spawn_spin(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_spawn_noise_t tfx__resolve_spawn_noise(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_spawn_emission_t tfx__resolve_spawn_emission(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfx_gpu_spawn_path tfx__gpu_spawn_path(const tfx_shared_properties_t *shared_properties, tfxSharedEmitterFlags shared_flags);
tfxINTERNAL tfxGPUSpawnBlockFlags tfx__generated_grid_setup(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter, tfxU32 *grid_points);
tfxINTERNAL void tfx__advance_generated_grid(tfx_spawn_work_entry_t *entry, tfx_particle_emitter_state_t &emitter);
tfxINTERNAL tfxU32 tfx__grid_march_length(tfxU32 shape, tfxGPUSpawnBlockFlags flags, const tfxU32 *grid_points);
tfxINTERNAL void tfx__grid_march_point(tfxU32 shape, tfxGPUSpawnBlockFlags flags, const tfxU32 *grid_points, tfxU32 position, tfxU32 *coordinates);
tfxINTERNAL tfxU32 tfx__grid_march_position(tfxU32 shape, tfxGPUSpawnBlockFlags flags, const tfxU32 *grid_points, tfx_vec3_t grid_coords);
tfxINTERNAL tfx_vec3_t tfx__generate_grid_offset(const tfx_gpu_spawn_block_t *block, tfxU32 uid, tfxU32 spawn_index, tfx_vec3_t *face_normal);
tfxAPI_EDITOR tfx_gpu_spawn_path tfx__get_emitter_gpu_spawn_path(tfx_effect_descriptor emitter);
tfxINTERNAL bool tfx__gpu_spawn_supports(const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL bool tfx__gpu_generates_spawns(tfx_stage pm, const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL void tfx__build_gpu_spawn_block(tfx_stage pm, const tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter, tfx_gpu_spawn_block_t *block);
tfxINTERNAL bool tfx__build_gpu_spawn_run(const tfx_spawn_work_entry_t *entry, const tfx_user_spawn_run_t &spawn_run, tfxU32 first_spawn, tfx_gpu_spawn_run_t *run, tfx_gpu_spawn_multipliers_t *multipliers);
tfxAPI_EDITOR void tfx__generate_gpu_spawn(const tfx_gpu_spawn_block_t *block, const tfx_gpu_spawn_run_t *run, const tfx_gpu_spawn_multipliers_t *multipliers, tfxU32 spawn_index, tfx_gpu_particle_spawn_t *spawn, float *image_frame);
tfxINTERNAL void tfx__spawn_particle_generated(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__call_spawn_callback(tfx_spawn_work_entry_t *entry, const tfx_particle_emitter_state_t &emitter);
tfxINTERNAL void tfx__spawn_particle_noise(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_motion_randomness(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_weight(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_velocity(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_image_frame(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_age(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__do_spawn_work(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__spawn_particle_init_spawn_points(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_point(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_user_locations(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_user_location_ages(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_user_location_tweaks(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_user_location_shape_scale(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__run_spawn_pipeline(tfx_stage pm, tfx_spawn_work_entry_t *work_entry, tfx_particle_emitter_state_t &emitter);
tfxINTERNAL void tfx__sample_effect_spawn_controls(tfx_graph_list_t *graph_list, tfxEffectPropertyFlags effect_flags, float age, double oscillator_time, tfx_parent_spawn_controls_t *spawn_controls);
tfxINTERNAL void tfx__spawn_particle_other_emitter(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_other_ribbon_emitter(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_other_emitter_single(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_line(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_line_start(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_area(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_bitmap(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_ellipsoid(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_disc(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_cylinder(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_icosphere_random(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_icosphere(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_path(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_path_start(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_micro_update(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_spin(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__spawn_particle_size(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__spawn_static_ribbons(tfxU32 ribbon_emitter_index, tfx_work_queue_t *queue, void *data);

typedef float(*tfx_easing_function)(float);

tfxINTERNAL tfxWideFloat tfx__wide_ease_constant(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_smoothstep(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_linear(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_out_in(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_in_cubic(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_out_cubic(tfxWideFloat t);
tfxINTERNAL tfxWideFloat tfx__wide_ease_in_out_cubic(tfxWideFloat t);

tfxINTERNAL float tfx__ease_constant(float t);
tfxINTERNAL float tfx__ease_smoothstep(float t);
tfxINTERNAL float tfx__ease_linear(float t);
tfxINTERNAL float tfx__ease_out_in(float t);
tfxINTERNAL float tfx__ease_in_cubic(float t);
tfxINTERNAL float tfx__ease_out_cubic(float t);
tfxINTERNAL float tfx__ease_in_out_cubic(float t);

tfxINTERNAL tfx_wide_easing_function tfx__get_wide_easing_function(tfx_graph_easing_type type);
tfxINTERNAL tfx_easing_function tfx__get_easing_function(tfx_graph_easing_type type);

tfxINTERNAL inline float tfx__bezier_sampler(float t, float node1, float curve1, float curve2, float node2) {
	float u = 1 - t;
	float w1 = u * u * u;
	float w2 = 3 * u * u * t;
	float w3 = 3 * u * t * t;
	float w4 = t * t * t;
	return w1 * node1 + w2 * curve1 + w3 * curve2 + w4 * node2;
}

tfxINTERNAL inline float tfx__linear_sampler(float from, float to, float t) {
	return from + (to - from) * t;
}

tfxINTERNAL inline bool tfx__graph_can_oscillate(tfx_graph_t *graph) {
	return graph->easing_type != tfxGraphEasingType_constant && graph->flags & tfxGraphFlags_enable_oscillator && graph->oscillator.amplitude != 0.f && graph->oscillator.frequency != 0.f;
}

tfxINTERNAL inline bool tfx__graph_has_bezier_curves(tfx_graph_t *graph) {
	return graph->flags & tfxGraphFlags_use_bezier_sampling && graph->easing_type != tfxGraphEasingType_constant;
}

//Samples 0 everywhere, so whatever it drives can be skipped
tfxINTERNAL inline bool tfx__graph_is_zero(tfx_graph_t *graph) {
	for (tfxU32 index = 0; index != graph->nodes.current_size; ++index) {
		const tfx_attribute_node_t &node = graph->nodes[index];
		if (node.value != 0.f || node.left.y != 0.f || node.right.y != 0.f) {
			return false;
		}
	}
	return true;
}

tfxINTERNAL void tfx__control_particles(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_age(tfx_work_queue_t *queue, void *data);
//The fused transform/spin/size/color/hide/image_frame pass: one loop over the bank, one whole write per instance.
tfxINTERNAL void tfx__control_particle_instances(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_image_frame_warmup(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_uid(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_uid_warmup(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_capture_spawn_locations(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__control_particle_line_behaviour_kill(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_particle_line_behaviour_loop(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__control_particle_transform_warmup(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__control_ribbons(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_ribbons_ages(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_ribbon_path_age(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_ribbon_attributes(tfx_work_queue_t *queue, void *data);
tfxINTERNAL void tfx__control_ribbon_hide(tfx_work_queue_t *queue, void *data);

tfxINTERNAL void tfx__update_ribbon_buffer_requirements(tfx_stage pm);
tfxINTERNAL void tfx__reset_ribbon_buffer_requirements(tfx_stage pm);

tfxINTERNAL bool tfx__control_profile_has_noise(tfxEmitterControlProfileFlags flags);
tfxINTERNAL void tfx__init_particle_soa(tfx_soa_buffer_t *buffer, tfx_particle_soa_t *soa, tfxU32 reserve_amount, tfxEmitterControlProfileFlags control_profile);
tfxINTERNAL void tfx__init_particle_location_soa(tfx_soa_buffer_t *buffer, tfx_spawn_points_soa_t *soa, tfxU32 reserve_amount);
tfxINTERNAL void tfx__init_ribbons_soa(tfx_soa_buffer_t *buffer, tfx_ribbon_soa_t *soa, tfxU32 reserve_amount);
tfxINTERNAL inline bool tfx__is_graph_transform_rotation(tfx_graph_type type) {
	return type == tfxTransform_roll || type == tfxTransform_pitch || type == tfxTransform_yaw;
}

tfxINTERNAL inline bool tfx__is_graph_emitter_dimension(tfx_graph_type type) {
	return type == tfxProperty_emitter_width || type == tfxProperty_emitter_height || type == tfxProperty_emitter_depth;
}

tfxINTERNAL inline bool tfx__is_graph_translation(tfx_graph_type type) {
	return type == tfxTransform_translate_x || type == tfxTransform_translate_y || type == tfxTransform_translate_z;
}

tfxINTERNAL inline bool tfx__is_graph_base_spin(tfx_graph_type type) {
	return type == tfxBase_roll_spin || type == tfxBase_pitch_spin || type == tfxBase_yaw_spin;
}

tfxINTERNAL inline bool tfx__is_graph_variation_spin(tfx_graph_type type) {
	return type == tfxVariation_roll_spin || type == tfxVariation_pitch_spin || type == tfxVariation_yaw_spin;
}

tfxINTERNAL inline bool tfx__is_graph_overtime_spin(tfx_graph_type type) {
	return type == tfxOvertime_roll_spin || type == tfxOvertime_pitch_spin || type == tfxOvertime_yaw_spin;
}

tfxINTERNAL inline bool tfx__is_graph_emission(tfx_graph_type type) {
	return type == tfxProperty_emission_pitch || type == tfxProperty_emission_yaw;
}

tfxINTERNAL inline bool tfx__is_graph_force(tfx_graph_type type) {
	return type == tfxForce_profile;
}

tfxINTERNAL inline bool tfx__is_graph_particle_size(tfx_graph_type type) {
	return    type == tfxBase_width || type == tfxBase_height ||
		type == tfxVariation_width || type == tfxVariation_height ||
		type == tfxOvertime_width || type == tfxOvertime_height;
}

tfxINTERNAL void tfx__initialise_effect_graphs(tfx_graph_list_t *graph_list, tfxU32 bucket_size = 8);
tfxINTERNAL void tfx__initialise_emitter_graphs(tfx_graph_list_t *graph_list, tfxU32 bucket_size = 8);
tfxINTERNAL void tfx__initialise_ribbon_graphs(tfx_graph_list_t *graph_list, tfxU32 bucket_size = 8);
tfxINTERNAL void tfx__initialise_force_graphs(tfx_graph_list_t *graph_list, tfxU32 bucket_size = 2);
tfxINTERNAL tfxErrorFlags tfx__load_effect_library_package(tfx_package package, tfx_library lib, tfx_shape_loader shape_loader, tfx_uv_lookup uv_lookup, void *user_data = nullptr, bool shapes_from_recorded_hashes = false);
tfxINTERNAL void tfx__build_gpu_shape_data(tfx_vector_t<tfx_image_data_t> *particle_shapes, tfx_gpu_shapes shape_data, tfx_uv_lookup uv_lookup);
//Works out a shape's format from its bytes, for library files written before file version 6 recorded one
tfxAPI_EDITOR tfx_image_format tfx__detect_image_format(const void *image_data, tfxU64 image_size);
tfxAPI_EDITOR tfx_image_format tfx__refreshed_image_format(const void *image_data, tfxU64 image_size, tfx_image_format current_format);
tfxINTERNAL bool tfx__read_image_dimensions(const void *image_data, tfxU64 image_size, tfxU32 *width, tfxU32 *height, tfxU32 *layers, bool *layered);
tfxAPI_EDITOR void tfx__record_library_shape_file(tfx_library library, tfxKey image_hash, const char *file_name, const void *image_data, tfxU64 image_size);

//--------------------------------
//Animation manager internal functions - animation manager is used to playback pre-recorded effects
//--------------------------------
tfxINTERNAL tfxAnimationID tfx__allocate_animation_instance(tfx_animation_manager animation_manager);
tfxINTERNAL void tfx__free_animation_instance(tfx_animation_manager animation_manager, tfxU32 index);
tfxINTERNAL void tfx__rebuild_animation_ribbon_buckets(tfx_animation_manager animation_manager);
tfxINTERNAL void tfx__add_effect_emitter_properties(tfx_animation_manager animation_manager, tfx_effect_descriptor effect, tfx_vector_t<tfxU32> &emitter_property_map, tfx_vector_t<tfxU32> &ribbon_property_map, bool *has_animated_shape);
tfxINTERNAL tfx_animation_manager tfx__create_animation_manager(tfxU32 max_instances);

//--------------------------------
//effect manager internal functions
//--------------------------------
tfxINTERNAL tfx_effect_index_t tfx__get_effect_slot(tfx_stage pm);
tfxINTERNAL void tfx__reset_effect_instance_data(tfx_effect_instance_data_t *instance_data);
tfxINTERNAL void tfx__free_effect_instance_data(tfx_effect_instance_data_t *instance_data);
tfxINTERNAL tfxU32 tfx__get_emitter_slot(tfx_stage pm);
tfxINTERNAL tfxU32 tfx__get_ribbon_slot(tfx_stage pm);
tfxINTERNAL void tfx__add_warmup_effect(tfx_stage pm, tfxEffectID, float millisecs);
tfxAPI_EDITOR tfxEffectID tfx__add_effect_to_stage(tfx_stage pm, tfx_effect_descriptor effect);
tfxAPI_EDITOR void tfx__restart_stage_effect(tfx_stage pm, tfxU32 effect_slot);
tfxAPI_EDITOR void tfx__purge_expired_effects(tfx_stage pm);
tfxINTERNAL void tfx__free_particle_list(tfx_stage pm, tfxU32 index);
tfxINTERNAL void tfx__free_spawn_location_list(tfx_stage pm, tfxU32 index);
tfxINTERNAL void tfx__free_all_particle_lists(tfx_stage pm);
tfxINTERNAL void tfx__free_all_spawn_location_lists(tfx_stage pm);
tfxINTERNAL void tfx__free_all_user_spawn_locations(tfx_stage pm);
tfxAPI_EDITOR void tfx__apply_user_spawn_locations(tfx_stage pm, float frame_length);
tfxINTERNAL void tfx__clear_user_spawn_locations(struct tfx_user_spawn_locations_s *user_locations);
tfxINTERNAL void tfx__order_effect_sprites(tfx_effect_layer_t *effect_layer, tfx_stage pm);

tfxINTERNAL void tfx__init_common_stage(tfx_stage pm, tfxU32 max_particles, unsigned int effects_limit, bool double_buffered_sprites, bool dynamic_sprite_allocation, tfxU32 mt_batch_size);
tfxINTERNAL bool tfx__valid_effect_id(tfx_stage pm, tfxEffectID id);
tfxINTERNAL bool tfx__effect_id_in_range(tfx_stage pm, tfxEffectID id);
tfxINTERNAL void tfx__free_effect_slot(tfx_stage pm, tfx_effect_index_t effect_index);
tfxINTERNAL void tfx__retire_effect_slots(tfx_stage pm);
tfxINTERNAL bool tfx__valid_animation_id(tfx_animation_manager animation_manager, tfxAnimationID id);

//--------------------------------
//Effect templates
//--------------------------------
tfxINTERNAL void tfx__add_template_path(tfx_effect_template effect_template, tfx_effect_descriptor effect_emitter, const char *path);
tfxINTERNAL void tfx__apply_template_override(tfx_effect_template effect_template, tfx_template_override_t *template_override);
tfxINTERNAL void tfx__set_template_override(tfx_effect_template effect_template, tfx_template_override_t *template_override);
tfxINTERNAL void tfx__replay_template_overrides(tfx_effect_template effect_template);

//--------------------------------
//Library functions, internal/Editor functions
//--------------------------------
tfxINTERNAL void tfx__prepare_library_effect_template_path(tfx_library library, const char *path, tfx_effect_template effect);
tfxINTERNAL void tfx__update_effect_template(tfx_effect_template effect, tfx_effect_descriptor latest_effect);
tfxINTERNAL void tfx__build_all_library_paths(tfx_library library);
tfxINTERNAL tfx_str64_t tfx__get_name_from_path(const char *path);

//------------------------------------------------------------
//Section API_Functions
//------------------------------------------------------------

#endif		//__cpluscplus

#endif //TIMELINEFX_INTERNAL_H
